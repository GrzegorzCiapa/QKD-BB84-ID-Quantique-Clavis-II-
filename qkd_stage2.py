#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
QKD (Clavis II / BB84) - Etap 2: weryfikacja integralnosci, analiza entropii,
post-processing porownawczy i certyfikacja statystyczna NIST SP 800-22.

Skrypt zachowuje 100% zgodnosc matematyczna baterii 12 testow NIST SP 800-22
oraz formatu raportow ze skryptem eqrng_stage2.py (IQM Odra 5), umozliwiajac
bezposrednie porownanie jakosci losowosci BB84 vs EQRNG w pracy inzynierskiej.

Uzycie:
    python qkd_stage2.py                                    # domyslne pliki w katalogu
    python qkd_stage2.py --key klucz_qkd_1M.bin             # wlasna sciezka klucza
    python qkd_stage2.py --key klucz.bin --ids ids.txt --rawlogs rawlogs_20261204_klucz
    python qkd_stage2.py --demo                             # test skryptu na danych syntetycznych

Wejscie (katalog roboczy):
    - klucz_qkd_1M.bin           (wymagany: binarny ciag klucza lub .txt '0'/'1')
    - klucz_qkd_1M_ids.txt       (opcjonalny: lista 64-bitowych KeyID pobranych paczek)
    - rawlogs_20261204_klucz     (opcjonalny: log sesji QKDSequence z Clavis II)
"""
import os
import sys
import re
import json
import csv
import math
import time
import hashlib
import datetime
import argparse

import numpy as np
from scipy.special import erfc, gammaincc
from scipy.stats import norm
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ALPHA = 0.01
N_RAW_SINGLE = 1_000_000       # dlugosc ciagu do testow pojedynczych (jak w EQRNG)
K_SEQ = 100                    # liczba podciagow w analizie wielosekwencyjnej
N_SUB_RAW = 10_000             # 100 x 10 000 = 1 000 000 bitow (miesci sie w 1 050 112)
N_SUB_XOR = 5_000              # 100 x 5 000 = 500 000 bitow (po XOR-folding 2:1)
PACKET_BITS = 256              # rozmiar pojedynczej paczki z Key Managera (32 B)
DPI = 300
T0 = time.time()

FILES_DEFAULT = {
    "key": "klucz_qkd_1M.bin",
    "ids": "klucz_qkd_1M_ids.txt",
    "rawlogs": "rawlogs_20261204_klucz",
}


def log(msg=""):
    print(msg, flush=True)


def hdr(title):
    log("\n" + "=" * 78)
    log(title)
    log("=" * 78)


def json_default(o):
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        return float(o)
    if isinstance(o, np.bool_):
        return bool(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    raise TypeError(f"Nieserializowalny typ: {type(o)}")


# ----------------------------------------------------------------------------
# Sekcja 1: Wczytywanie klucza QKD, pliku KeyID i logu rawlogs
# ----------------------------------------------------------------------------
def load_qkd_bits(path):
    """
    Wczytuje klucz QKD jako tablice np.uint8 (wartosci 0/1):
    - dla plikow .bin: rozpakowanie bitow MSB-first (np.unpackbits),
    - dla plikow .txt: odczyt znakow '0'/'1' (biale znaki ignorowane).
    """
    if not os.path.isfile(path):
        raise FileNotFoundError(f"Brak pliku klucza QKD: {path}")
    ext = os.path.splitext(path)[1].lower()
    raw = np.fromfile(path, dtype=np.uint8)
    if ext == ".txt":
        valid = (raw == 48) | (raw == 49)
        white = np.isin(raw, (9, 10, 13, 32))
        if np.any(~(valid | white)):
            raise ValueError(f"Plik tekstowy {path} zawiera znaki inne niz '0', '1' i biale znaki.")
        bits = (raw[valid] - 48).astype(np.uint8)
        file_sha = hashlib.sha256(raw.tobytes()).hexdigest()
    else:
        bits = np.unpackbits(raw).astype(np.uint8)
        file_sha = hashlib.sha256(raw.tobytes()).hexdigest()
    return bits, len(raw), file_sha


def inspect_key_ids(path, n_bits):
    """Weryfikuje unikalnosc identyfikatorow paczek 256-bitowych z klucz_qkd_1M_ids.txt."""
    if not path or not os.path.isfile(path):
        log(f"[info] Brak pliku KeyID ({path}) - pomijam weryfikacje ID (plik opcjonalny).")
        return {"present": False}

    with open(path, "r", encoding="utf-8") as f:
        lines = [ln.strip() for ln in f if ln.strip()]

    n_ids = len(lines)
    unique_ids = set(lines)
    n_unique = len(unique_ids)
    expected_packets = n_bits // PACKET_BITS
    dups = n_ids - n_unique

    # Parsowanie wartosci hex (hw lw -> 64-bit int) do wykrycia cykli destylacji
    parsed = []
    for ln in lines:
        parts = ln.split()
        if len(parts) == 2:
            parsed.append((int(parts[0], 16) << 32) | int(parts[1], 16))
        else:
            parsed.append(int(ln.replace(" ", ""), 16))

    # W Clavis II Key Manager wydaje ID malejaco w obrebie cyklu (krok -2 lub -1);
    # dodatni skok (parsed[i] > parsed[i-1]) oznacza nowy cykl destylacji.
    cycles = []
    if parsed:
        start_idx = 0
        for i in range(1, len(parsed)):
            if parsed[i] > parsed[i - 1]:
                cycles.append({
                    "cycle_index": len(cycles) + 1,
                    "packets": i - start_idx,
                    "bits": (i - start_idx) * PACKET_BITS,
                    "id_first_hex": hex(parsed[start_idx]),
                    "id_last_hex": hex(parsed[i - 1]),
                })
                start_idx = i
        cycles.append({
            "cycle_index": len(cycles) + 1,
            "packets": len(parsed) - start_idx,
            "bits": (len(parsed) - start_idx) * PACKET_BITS,
            "id_first_hex": hex(parsed[start_idx]),
            "id_last_hex": hex(parsed[-1]),
        })

    info = {
        "present": True,
        "path": path,
        "total_ids": n_ids,
        "unique_ids": n_unique,
        "duplicates": dups,
        "expected_packets_from_bits": expected_packets,
        "count_matches_key_length": (n_ids == expected_packets),
        "detected_distillation_cycles": len(cycles),
        "cycles": cycles,
    }
    log(f"  KeyID w pliku: {n_ids} (oczekiwane paczki 256 b: {expected_packets}) -> "
        f"{'OK' if info['count_matches_key_length'] else 'NIEZGODNOSC'}")
    log(f"  Unikalne KeyID: {n_unique}/{n_ids} (duplikaty: {dups}) -> {'OK' if dups == 0 else 'BLAD!'}")
    log(f"  Wykryte bloki destylacji w KeyID: {len(cycles)}")
    for c in cycles:
        log(f"    Cykl {c['cycle_index']:>2}: {c['packets']:>4} paczek ({c['bits']:>7} bitow), "
            f"ID {c['id_last_hex']} .. {c['id_first_hex']}")
    return info


def parse_rawlogs_latest_session(path):
    """
    Parsuje plik rawlogs z Clavis II i wyodrebnia ostatnia sesje QKDSequence,
    ktora zakonczyla sie przynajmniej jednym udanym cyklem destylacji.
    """
    if not path or not os.path.isfile(path):
        # Proba automatycznego znalezienia standardowej nazwy 'rawlogs'
        if os.path.isfile("rawlogs"):
            path = "rawlogs"
        else:
            log(f"[info] Brak pliku rawlogs ({path}) - pomijam analize logu (plik opcjonalny).")
            return {"present": False}

    line_re = re.compile(r"^(\d{4}-\d{2}-\d{2}-\d{2}:\d{2}:\d{2})\s+-\s+\w+\s+-\s+\d+\s+(\S+)(?:\s+(.*))?$")
    sessions = []
    cur_sess = None
    cur_dist = None

    with open(path, "r", encoding="utf-8", errors="replace") as f:
        for raw_ln in f:
            m = line_re.match(raw_ln.strip())
            if not m:
                continue
            ts, key, val = m.group(1), m.group(2), (m.group(3) or "").strip()

            if key == "SOFTWARE_START" and val == "QKDSequence":
                cur_sess = {
                    "start_time": ts,
                    "line_length_m": None,
                    "visibilities": {},
                    "cycles": [],
                }
                sessions.append(cur_sess)
                cur_dist = None
                continue

            if cur_sess is None:
                continue

            if key == "LINE_LENGTH_MEASUREMENT_RESULTS" and cur_sess["line_length_m"] is None:
                try:
                    v = float(val)
                    if v > 100.0:
                        cur_sess["line_length_m"] = v
                except ValueError:
                    pass
            elif key in ("VISIBILITY_S1_RESULTS", "VISIBILITY_S2_RESULTS",
                         "VISIBILITY_S3_RESULTS", "VISIBILITY_S4_RESULTS"):
                try:
                    cur_sess["visibilities"][key.split("_")[1]] = float(val)
                except ValueError:
                    pass
            elif key == "DISTILLATION_START":
                cur_dist = {"start_time": ts}
            elif cur_dist is not None:
                if key in ("SIFTING_BITS_BEFORE_BB84", "SIFTING_ONE_BOB_BASIS",
                           "SIFTING_ONE_BOB_VALUES", "SIFTING_BITS_AFTER_BB84",
                           "SIFTING_RANDOM_SIFTED_KEY", "PRIVACY_AMPLIFICATION_QBER",
                           "PRIVACY_AMPLIFICATION_BITS_AFTER",
                           "PRIVACY_AMPLIFICATION_RANDOM_SECRET_KEY",
                           "DISTILLATION_SECRET_BITS"):
                    try:
                        cur_dist[key] = float(val)
                    except ValueError:
                        pass
                elif key == "DISTILLATION_RESULT":
                    cur_dist["result"] = val
                    cur_dist["stop_time"] = ts
                    cur_sess["cycles"].append(cur_dist)
                    cur_dist = None
            elif key == "SECRET_KEY_RATE" and cur_sess["cycles"]:
                try:
                    cur_sess["cycles"][-1]["SECRET_KEY_RATE"] = float(val)
                except ValueError:
                    pass

    valid_sessions = [
        s for s in sessions
        if any(c.get("result") == "Succeeded" for c in s["cycles"])
    ]
    if not valid_sessions:
        log(f"[ostrzezenie] W {path} nie znaleziono zadnej sesji QKDSequence z udana destylacja.")
        return {"present": True, "path": path, "session_found": False}

    sess = valid_sessions[-1]
    succ = [c for c in sess["cycles"] if c.get("result") == "Succeeded"]
    qbers = [c["PRIVACY_AMPLIFICATION_QBER"] for c in succ if "PRIVACY_AMPLIFICATION_QBER" in c]
    skrs = [c["SECRET_KEY_RATE"] for c in succ if "SECRET_KEY_RATE" in c]
    sifted_ones = [c["SIFTING_ONE_BOB_VALUES"] for c in succ if "SIFTING_ONE_BOB_VALUES" in c]
    pa_ones = [
        c["PRIVACY_AMPLIFICATION_RANDOM_SECRET_KEY"] / c["PRIVACY_AMPLIFICATION_BITS_AFTER"]
        for c in succ
        if c.get("PRIVACY_AMPLIFICATION_BITS_AFTER", 0) > 0
        and "PRIVACY_AMPLIFICATION_RANDOM_SECRET_KEY" in c
    ]
    total_secret_bits = int(sum(c.get("DISTILLATION_SECRET_BITS", 0) for c in succ))
    total_sifted_bits = int(sum(c.get("SIFTING_BITS_AFTER_BB84", 0) for c in succ))

    summary = {
        "present": True,
        "path": path,
        "session_found": True,
        "session_start": sess["start_time"],
        "line_length_m": sess["line_length_m"],
        "visibilities": sess["visibilities"],
        "cycles_total": len(sess["cycles"]),
        "cycles_succeeded": len(succ),
        "total_sifted_bits": total_sifted_bits,
        "total_secret_bits_distilled": total_secret_bits,
        "qber_mean": float(np.mean(qbers)) if qbers else float("nan"),
        "qber_min": float(np.min(qbers)) if qbers else float("nan"),
        "qber_max": float(np.max(qbers)) if qbers else float("nan"),
        "skr_mean_bps": float(np.mean(skrs)) if skrs else float("nan"),
        "sifted_ones_mean": float(np.mean(sifted_ones)) if sifted_ones else float("nan"),
        "pa_ones_mean": float(np.mean(pa_ones)) if pa_ones else float("nan"),
    }

    log(f"\n  [rawlogs] Ostatnia sesja QKDSequence: start {sess['start_time']}, "
        f"dlugosc linii = {sess['line_length_m']} m")
    if sess["visibilities"]:
        vis_str = ", ".join(f"{k}={100*v:.2f}%" for k, v in sorted(sess["visibilities"].items()))
        log(f"  [rawlogs] Widzialnosc interferometru: {vis_str}")
    log(f"  [rawlogs] Cykle destylacji: {len(succ)}/{len(sess['cycles'])} Succeeded, "
        f"lacznie tajnych bitow = {total_secret_bits}")
    log(f"  [rawlogs] QBER: srednia = {100*summary['qber_mean']:.3f}% "
        f"(zakres {100*summary['qber_min']:.3f}% .. {100*summary['qber_max']:.3f}%)")
    if skrs:
        log(f"  [rawlogs] SKR (srednia z raportowanych): {summary['skr_mean_bps']:.1f} bit/s")
    if sifted_ones and pa_ones:
        log(f"  [rawlogs] Efekt Privacy Amplification (Toeplitz): "
            f"udzial '1' przed PA = {100*summary['sifted_ones_mean']:.2f}% -> "
            f"po PA = {100*summary['pa_ones_mean']:.2f}%")
    return summary


# ----------------------------------------------------------------------------
# MODUL 1: Integralnosc klucza QKD, weryfikacja KeyID/rawlogs i niezaleznosc polowek
# ----------------------------------------------------------------------------
def pair_metrics(a, b):
    n = min(len(a), len(b))
    a, b = a[:n], b[:n]
    ham = float(np.count_nonzero(a != b)) / n
    af, bf = a.astype(np.float64), b.astype(np.float64)
    sa, sb = af.std(), bf.std()
    r = float(np.mean((af - af.mean()) * (bf - bf.mean())) / (sa * sb)) if sa > 0 and sb > 0 else float("nan")
    joint = np.bincount(a.astype(np.intp) * 2 + b.astype(np.intp), minlength=4).astype(np.float64) / n
    px = np.array([joint[0] + joint[1], joint[2] + joint[3]])
    py = np.array([joint[0] + joint[2], joint[1] + joint[3]])
    mi = 0.0
    for i in range(2):
        for j in range(2):
            pij = joint[i * 2 + j]
            if pij > 0:
                mi += pij * math.log2(pij / (px[i] * py[j]))
    mi = max(mi, 0.0)
    g = 2.0 * n * math.log(2) * mi          # statystyka G ~ chi2(1) przy niezaleznosci
    p_ind = float(gammaincc(0.5, g / 2.0))
    return {
        "n_compared": int(n),
        "hamming_norm": ham,
        "pearson_r": r,
        "mutual_info_bits": mi,
        "G_stat": g,
        "independence_p_value": p_ind,
    }


def run_module1(qkd_bits, n_bytes, file_sha, ids_path, rawlogs_path):
    hdr("MODUL 1: weryfikacja integralnosci klucza QKD, KeyID, rawlogs i niezaleznosci")
    n = len(qkd_bits)
    ones = int(np.count_nonzero(qkd_bits))
    zeros = n - ones
    p1 = ones / n
    p0 = zeros / n

    log(f"  Rozmiar klucza: {n} bitow ({n_bytes} bajtow, {n // PACKET_BITS} paczek po {PACKET_BITS} b)")
    log(f"  SHA-256 pliku wejsciowego: {file_sha}")
    log(f"  Bilans bitow: 0 -> {zeros} ({100*p0:.4f}%), 1 -> {ones} ({100*p1:.4f}%), "
        f"bias = {100*(p1 - 0.5):+.4f}%")

    ids_info = inspect_key_ids(ids_path, n)
    raw_info = parse_rawlogs_latest_session(rawlogs_path)

    # Kontrola niezaleznosci wewnetrznej: 1. polowa vs 2. polowa oraz paczki parzyste vs nieparzyste
    half = n // 2
    m_halves = pair_metrics(qkd_bits[:half], qkd_bits[half:2 * half])

    n_pkt = (n // PACKET_BITS) // 2 * 2
    pkts = qkd_bits[: n_pkt * PACKET_BITS].reshape(n_pkt, PACKET_BITS)
    m_packets = pair_metrics(pkts[0::2].ravel(), pkts[1::2].ravel())

    log("\n  Kontrola niezaleznosci wewnetrznej (brak powtorzen/korelacji miedzy paczkami):")
    log("  Para                     | Hamming | Pearson r  | I(X;Y) [bit] | p(niezal.)")
    for label, m in (("1. polowa vs 2. polowa", m_halves),
                     ("Paczki parz. vs nieparz.", m_packets)):
        log(f"  {label:<24} | {m['hamming_norm']:.5f} | {m['pearson_r']:+.6f} | "
            f"{m['mutual_info_bits']:.3e}  | {m['independence_p_value']:.4f}")

    return {
        "n_bits": int(n),
        "n_bytes": int(n_bytes),
        "file_sha256": file_sha,
        "frac_zeros": float(p0),
        "frac_ones": float(p1),
        "bias_ones": float(p1 - 0.5),
        "key_ids": ids_info,
        "rawlogs_session": raw_info,
        "internal_independence": {
            "first_half_vs_second_half": m_halves,
            "even_packets_vs_odd_packets": m_packets,
        },
    }


# ----------------------------------------------------------------------------
# MODUL 2: Entropia Shannona, min-entropia i rozklad wzorcow m-bitowych
# ----------------------------------------------------------------------------
def block_codes(bits, m):
    nb = len(bits) // m
    b = bits[: nb * m].reshape(nb, m)
    codes = np.zeros(nb, dtype=np.int64)
    for k in range(m):
        codes = (codes << 1) | b[:, k]
    return codes, nb


def pattern_stats(bits, m):
    codes, nb = block_codes(bits, m)
    counts = np.bincount(codes, minlength=2 ** m)
    p = counts / nb
    nz = p[p > 0]
    h1 = float(-np.sum(nz * np.log2(nz)) / m)
    hinf = float(-math.log2(p.max()) / m)
    ideal = 1.0 / 2 ** m
    chi2 = float(nb * np.sum((p - ideal) ** 2 / ideal))
    return {
        "m": m,
        "n_blocks": int(nb),
        "p": p,
        "H1_per_bit": h1,
        "Hinf_per_bit": hinf,
        "rmse_vs_ideal": float(np.sqrt(np.mean((p - ideal) ** 2))),
        "max_abs_dev": float(np.max(np.abs(p - ideal))),
        "chi2": chi2,
        "chi2_p_value": float(gammaincc((2 ** m - 1) / 2.0, chi2 / 2.0)),
    }


def run_module2(qkd_bits):
    hdr("MODUL 2: entropia i rozklad wzorcow m-bitowych (klucz QKD po PA Clavis II)")
    out = {}
    log(" m | bloki     | H1/bit   | Hmin/bit | RMSE(ideal) | max|dev|  | p(chi2)")
    for m in (1, 2, 3, 4, 8):
        s = pattern_stats(qkd_bits, m)
        out[m] = s
        log(f" {m} | {s['n_blocks']:>9d} | {s['H1_per_bit']:.6f} | {s['Hinf_per_bit']:.6f} | "
            f"{s['rmse_vs_ideal']:.3e}  | {s['max_abs_dev']:.3e} | {s['chi2_p_value']:.4f}")
    return out


# ----------------------------------------------------------------------------
# MODUL 3: Post-processing porownawczy (von Neumann, XOR-folding 2:1, SHA-256)
# ----------------------------------------------------------------------------
def von_neumann(bits):
    n = len(bits) // 2 * 2
    a, b = bits[:n:2], bits[1:n:2]
    keep = a != b
    return a[keep].copy()            # 01 -> 0, 10 -> 1


def xor_fold(bits):
    n = len(bits) // 2 * 2
    return (bits[0:n:2] ^ bits[1:n:2]).astype(np.uint8)


def sha256_condition(bits):
    nblocks = len(bits) // 512
    if nblocks == 0:
        return np.zeros(0, dtype=np.uint8)
    data = np.packbits(bits[: nblocks * 512]).reshape(nblocks, 64)
    out = bytearray()
    for row in data:
        out += hashlib.sha256(row.tobytes()).digest()
    return np.unpackbits(np.frombuffer(bytes(out), dtype=np.uint8))


def bit_stats(bits):
    n = len(bits)
    if n == 0:
        return {
            "length": 0, "frac_zeros": float("nan"), "H_shannon": float("nan"),
            "H_min": float("nan"), "H8_shannon": float("nan"), "H8_min": float("nan"),
        }
    p0 = float(np.count_nonzero(bits == 0)) / n
    p1 = 1.0 - p0
    h1 = -sum(p * math.log2(p) for p in (p0, p1) if p > 0)
    hmin = -math.log2(max(p0, p1))
    h8 = h8m = float("nan")
    if n >= 8 * 512:
        s8 = pattern_stats(bits, 8)
        h8, h8m = s8["H1_per_bit"], s8["Hinf_per_bit"]
    return {
        "length": n, "frac_zeros": p0, "H_shannon": h1, "H_min": hmin,
        "H8_shannon": h8, "H8_min": h8m,
    }


def run_module3(qkd_bits):
    hdr("MODUL 3: post-processing porownawczy (surowy po PA, von Neumann, XOR-folding, SHA-256)")
    processed = {
        "raw": qkd_bits,
        "vn": von_neumann(qkd_bits),
        "xor": xor_fold(qkd_bits),
        "sha": sha256_condition(qkd_bits),
    }
    table = []
    for key, label in (
        ("raw", "QKD (po PA Clavis)"),
        ("vn", "von Neumann"),
        ("xor", "XOR-folding 2:1"),
        ("sha", "SHA-256 (512->256)"),
    ):
        st = bit_stats(processed[key])
        st.update({"sequence": "QKD_BB84", "method": label})
        table.append(st)

    log(f"{'Metoda':<22} {'Dlugosc':>9} {'%zer':>8} {'H1':>8} {'Hmin':>8} {'H8/bit':>8} {'Hmin8/bit':>9}")
    for r in table:
        log(f"{r['method']:<22} {r['length']:>9d} {100*r['frac_zeros']:>8.3f} "
            f"{r['H_shannon']:>8.5f} {r['H_min']:>8.5f} {r['H8_shannon']:>8.5f} {r['H8_min']:>9.5f}")
    log("\n  Uwaga: klucz wyjsciowy Clavis II przeszedl juz wewnetrzna faze Privacy Amplification"
        "\n  (haszowanie macierza Toeplitza), ktora zlikwidowala asymetrie detektorow APD D1/D2."
        "\n  Dodatkowe ekstraktory (vN, XOR, SHA-256) uruchomiono dla pelnego porownania z EQRNG.")
    return processed, table


# ----------------------------------------------------------------------------
# MODUL 4: 12 testow statystycznych NIST SP 800-22 (100% zgodne z EQRNG Etap 2)
# ----------------------------------------------------------------------------
def _clip(p):
    return float(min(1.0, max(0.0, p)))


def _res(ps, note="", extra=None, applicable=True):
    return {
        "applicable": applicable,
        "ps": {k: _clip(v) for k, v in ps.items()},
        "note": note,
        "extra": extra or {},
    }


def _na(note):
    return {"applicable": False, "ps": {}, "note": note, "extra": {}}


def t_frequency(b):
    n = len(b)
    if n < 100:
        return _na("n < 100")
    s = 2 * int(np.count_nonzero(b)) - n
    return _res({"Frequency": erfc(abs(s) / math.sqrt(n) / math.sqrt(2.0))})


def t_block_frequency(b, M=128):
    n = len(b)
    N = n // M
    if n < 100 or N < 1:
        return _na("n za male")
    blocks = b[: N * M].reshape(N, M)
    pi = blocks.sum(axis=1, dtype=np.int64) / M
    chi2 = 4.0 * M * np.sum((pi - 0.5) ** 2)
    note = f"M=128, N={N}" + (" (zalecenie NIST: N<100)" if N >= 100 else "")
    return _res({"BlockFrequency": gammaincc(N / 2.0, chi2 / 2.0)}, note)


def t_runs(b):
    n = len(b)
    if n < 100:
        return _na("n < 100")
    pi = np.count_nonzero(b) / n
    if abs(pi - 0.5) >= 2.0 / math.sqrt(n):
        return _res({"Runs": 0.0}, "warunek wstepny czestosci niespelniony -> p=0")
    v = 1 + int(np.count_nonzero(b[1:] != b[:-1]))
    p = erfc(abs(v - 2.0 * n * pi * (1 - pi)) / (2.0 * math.sqrt(2.0 * n) * pi * (1 - pi)))
    return _res({"Runs": p})


def t_longest_run(b):
    n = len(b)
    if n < 128:
        return _na("n < 128")
    if n >= 750_000:
        M, lo, hi = 10_000, 10, 16
        pi = np.array([0.0882, 0.2092, 0.2483, 0.1933, 0.1208, 0.0675, 0.0727])
    elif n >= 6272:
        M, lo, hi = 128, 4, 9
        pi = np.array([0.1174, 0.2430, 0.2493, 0.1752, 0.1027, 0.1124])
    else:
        M, lo, hi = 8, 1, 4
        pi = np.array([0.2148, 0.3672, 0.2305, 0.1875])
    N = n // M
    blocks = b[: N * M].reshape(N, M)
    run = np.zeros(N, dtype=np.int64)
    best = np.zeros(N, dtype=np.int64)
    for j in range(M):
        run = (run + 1) * blocks[:, j]
        np.maximum(best, run, out=best)
    idx = np.clip(best, lo, hi) - lo
    v = np.bincount(idx, minlength=len(pi)).astype(np.float64)
    chi2 = np.sum((v - N * pi) ** 2 / (N * pi))
    K = len(pi) - 1
    return _res({"LongestRun": gammaincc(K / 2.0, chi2 / 2.0)}, f"M={M}, N={N}, K={K}")


def t_rank(b):
    n = len(b)
    N = n // 1024
    if N < 38:
        return _na(f"n < 38912 (N={N} macierzy < 38)")
    arr = b[: N * 1024].reshape(N, 32, 32)
    rows = np.zeros((N, 32), dtype=np.int64)
    for k in range(32):
        rows = (rows << 1) | arr[:, :, k]
    used = np.zeros((N, 32), dtype=bool)
    rank = np.zeros(N, dtype=np.int64)
    ar = np.arange(N)
    for c in range(32):
        bit = ((rows >> c) & 1).astype(bool)
        cand = bit & ~used
        has = cand.any(axis=1)
        idx = cand.argmax(axis=1)
        pivot = rows[ar, idx]
        elim = bit & has[:, None]
        elim[ar[has], idx[has]] = False
        rows = np.where(elim, rows ^ pivot[:, None], rows)
        used[ar[has], idx[has]] = True
        rank += has
    f32 = int(np.count_nonzero(rank == 32))
    f31 = int(np.count_nonzero(rank == 31))
    f30 = N - f32 - f31
    pi = np.array([0.2887880951, 0.5775761902, 0.1336357147])
    f = np.array([f32, f31, f30], dtype=np.float64)
    chi2 = np.sum((f - N * pi) ** 2 / (N * pi))
    return _res({"Rank": math.exp(-chi2 / 2.0)}, f"N={N}", {"F32": f32, "F31": f31, "Frest": f30})


def t_dft(b):
    n = len(b) // 2 * 2
    if n < 1000:
        return _na("n < 1000")
    x = 2.0 * b[:n] - 1.0
    mod = np.abs(np.fft.rfft(x))[: n // 2]
    T = math.sqrt(math.log(1.0 / 0.05) * n)
    N0 = 0.95 * n / 2.0
    N1 = int(np.count_nonzero(mod < T))
    d = (N1 - N0) / math.sqrt(n * 0.95 * 0.05 / 4.0)
    return _res({"DFT": erfc(abs(d) / math.sqrt(2.0))}, f"N1={N1}, N0={N0:.1f}")


def t_nonoverlapping(b, template=(0, 0, 0, 0, 0, 0, 0, 0, 1), N=8):
    n = len(b)
    m = len(template)
    M = n // N
    if M < 2 * m or n < 1000:
        return _na("n za male")
    tcode = 0
    for t in template:
        tcode = (tcode << 1) | t
    W = np.zeros(N, dtype=np.float64)
    for i in range(N):
        blk = b[i * M:(i + 1) * M].astype(np.int64)
        L = M - m + 1
        code = np.zeros(L, dtype=np.int64)
        for k in range(m):
            code = (code << 1) | blk[k:k + L]
        pos = np.flatnonzero(code == tcode)
        cnt, last = 0, -m
        for p in pos:
            if p >= last + m:
                cnt += 1
                last = int(p)
        W[i] = cnt
    mu = (M - m + 1) / 2.0 ** m
    sigma2 = M * (1.0 / 2.0 ** m - (2 * m - 1) / 2.0 ** (2 * m))
    chi2 = np.sum((W - mu) ** 2 / sigma2)
    return _res({"NonOverlapping": gammaincc(N / 2.0, chi2 / 2.0)}, f"m={m}, N={N}, M={M}")


def t_overlapping(b, m=9, M=1032):
    n = len(b)
    N = n // M
    pi = np.array([0.364091, 0.185659, 0.139381, 0.100571, 0.0704323, 0.139865])
    if N * pi.min() < 5:
        return _na(f"N={N} za male (N*pi_min < 5)")
    blocks = b[: N * M].reshape(N, M).astype(np.int64)
    c = np.zeros((N, M + 1), dtype=np.int64)
    np.cumsum(blocks, axis=1, out=c[:, 1:])
    w = c[:, m:] - c[:, :-m]
    occ = np.minimum((w == m).sum(axis=1), 5)
    v = np.bincount(occ, minlength=6).astype(np.float64)
    chi2 = np.sum((v - N * pi) ** 2 / (N * pi))
    return _res({"Overlapping": gammaincc(5 / 2.0, chi2 / 2.0)}, f"m={m}, M={M}, N={N}")


def _cyc_counts(bits, m):
    n = len(bits)
    ext = np.concatenate((bits, bits[: m - 1])).astype(np.int64)
    codes = np.zeros(n, dtype=np.int64)
    for k in range(m):
        codes = (codes << 1) | ext[k:k + n]
    return np.bincount(codes, minlength=2 ** m)


def _psi2(bits, m):
    if m <= 0:
        return 0.0
    n = len(bits)
    c = _cyc_counts(bits, m).astype(np.float64)
    return (2.0 ** m / n) * float(np.sum(c ** 2)) - n


def t_serial(b):
    n = len(b)
    m = min(8, int(math.floor(math.log2(n))) - 3) if n > 16 else 0
    if m < 3:
        return _na("n za male dla testu serial")
    p1, p2, p3 = _psi2(b, m), _psi2(b, m - 1), _psi2(b, m - 2)
    d1, d2 = p1 - p2, p1 - 2 * p2 + p3
    return _res(
        {"Serial-p1": gammaincc(2.0 ** (m - 2), d1 / 2.0),
         "Serial-p2": gammaincc(2.0 ** (m - 3), d2 / 2.0)},
        f"m={m}" + ("" if m == 8 else " (zredukowane wg NIST: m < log2(n)-2)"),
    )


def _phi(bits, m):
    n = len(bits)
    c = _cyc_counts(bits, m).astype(np.float64) / n
    c = c[c > 0]
    return float(np.sum(c * np.log(c)))


def t_apen(b):
    n = len(b)
    m = min(8, int(math.floor(math.log2(n))) - 6) if n > 128 else 0
    if m < 2:
        return _na("n za male dla ApEn")
    ap = _phi(b, m) - _phi(b, m + 1)
    chi2 = 2.0 * n * (math.log(2.0) - ap)
    return _res(
        {"ApEn": gammaincc(2.0 ** (m - 1), chi2 / 2.0)},
        f"m={m}" + ("" if m == 8 else " (zredukowane wg NIST: m < log2(n)-5)"),
    )


def _cusum_p(z, n):
    if z <= 0:
        return 1.0
    sq = math.sqrt(n)
    k1 = np.arange(int(math.floor((-n / z + 1) / 4)), int(math.floor((n / z - 1) / 4)) + 1)
    s1 = np.sum(norm.cdf((4 * k1 + 1) * z / sq) - norm.cdf((4 * k1 - 1) * z / sq))
    k2 = np.arange(int(math.floor((-n / z - 3) / 4)), int(math.floor((n / z - 1) / 4)) + 1)
    s2 = np.sum(norm.cdf((4 * k2 + 3) * z / sq) - norm.cdf((4 * k2 + 1) * z / sq))
    return 1.0 - float(s1) + float(s2)


def t_cusum(b):
    n = len(b)
    if n < 100:
        return _na("n < 100")
    x = 2 * b.astype(np.int64) - 1
    zf = int(np.max(np.abs(np.cumsum(x))))
    zb = int(np.max(np.abs(np.cumsum(x[::-1]))))
    return _res({"Cusum-F": _cusum_p(zf, n), "Cusum-B": _cusum_p(zb, n)}, f"zF={zf}, zB={zb}")


def t_rev(b):
    n = len(b)
    x = 2 * b.astype(np.int64) - 1
    s = np.concatenate(([0], np.cumsum(x), [0]))
    J = int(np.count_nonzero(s == 0)) - 1
    if J < 1:
        return _na("J = 0 cykli")
    per_state = {}
    for st in range(-9, 10):
        if st == 0:
            continue
        xi = int(np.count_nonzero(s == st))
        per_state[st] = float(erfc(abs(xi - J) / math.sqrt(2.0 * J * (4 * abs(st) - 2))))
    pmin = min(per_state.values())
    ok = J >= 500
    return _res(
        {"RandExcVar-min": pmin},
        f"J={J}" + ("" if ok else " (< 500: test nie ma zastosowania wg NIST)"),
        {"J": J, "per_state": per_state},
        applicable=ok,
    )


TESTS = [
    ("1 Frequency (Monobit)", t_frequency),
    ("2 Block Frequency", t_block_frequency),
    ("3 Runs", t_runs),
    ("4 Longest Run of Ones", t_longest_run),
    ("5 Binary Matrix Rank", t_rank),
    ("6 DFT (Spectral)", t_dft),
    ("7 Non-overlapping Template", t_nonoverlapping),
    ("8 Overlapping Template", t_overlapping),
    ("9 Serial", t_serial),
    ("10 Approximate Entropy", t_apen),
    ("11 Cumulative Sums", t_cusum),
    ("12 Random Excursions Variant", t_rev),
]


def run_battery(bits):
    out = {}
    for name, fn in TESTS:
        try:
            out[name] = fn(bits)
        except Exception as e:  # noqa
            out[name] = _na(f"blad wykonania: {e}")
    return out


def status(entry, p):
    if not entry["applicable"]:
        return "N/D"
    return "PASS" if p >= ALPHA else "FAIL"


def print_battery(title, res, n):
    log(f"\n--- {title} (n = {n} bitow) ---")
    npass = ntot = 0
    for name, e in res.items():
        if not e["ps"]:
            log(f"  {name:<30} {'-':>10}   N/D   {e['note']}")
            continue
        for lab, p in e["ps"].items():
            st = status(e, p)
            if st != "N/D":
                ntot += 1
                npass += st == "PASS"
            log(f"  {name:<30} {lab:<15} p = {p:.6f}  {st:<5} {e['note']}")
    log(f"  Podsumowanie: zaliczone {npass}/{ntot} p-wartosci (alpha = {ALPHA})")
    return npass, ntot


# ----------------------------------------------------------------------------
# MODUL 5: Certyfikacja pojedynczych ciagow oraz analiza wielosekwencyjna
# ----------------------------------------------------------------------------
def multi_sequence(bits, K, n_sub):
    if len(bits) < K * n_sub:
        n_sub = len(bits) // K
    seqs = bits[: K * n_sub].reshape(K, n_sub)
    coll = {}
    for i in range(K):
        res = run_battery(np.ascontiguousarray(seqs[i]))
        for name, e in res.items():
            if not e["applicable"]:
                continue
            for lab, p in e["ps"].items():
                coll.setdefault((name, lab), []).append(p)
    out = {}
    p_hat = 1.0 - ALPHA
    for (name, lab), ps in coll.items():
        ps = np.array(ps)
        Ke = len(ps)
        if Ke < 50:
            out[lab] = {"test": name, "K_effective": Ke, "applicable": False}
            continue
        prop = float(np.mean(ps >= ALPHA))
        low = p_hat - 3.0 * math.sqrt(p_hat * (1 - p_hat) / Ke)
        hist, _ = np.histogram(ps, bins=10, range=(0.0, 1.0))
        exp = Ke / 10.0
        chi2 = float(np.sum((hist - exp) ** 2 / exp))
        pu = float(gammaincc(9 / 2.0, chi2 / 2.0))
        out[lab] = {
            "test": name, "K_effective": Ke, "n_sub": n_sub, "applicable": True,
            "proportion": prop, "prop_low": low, "prop_ok": prop >= low,
            "hist": hist.tolist(), "uniformity_p": pu, "uniformity_ok": pu >= 0.0001,
        }
    return out, n_sub


def print_multi(title, out, n_sub):
    log(f"\n--- Analiza wielosekwencyjna: {title} (K={K_SEQ} x {n_sub} bitow) ---")
    log(f"  {'Test':<16} {'K_eff':>5} {'Proporcja':>10} {'Dolna gr.':>10} {'Wynik':>6} {'p(jedn.)':>9} {'Wynik':>6}")
    for lab, r in out.items():
        if not r["applicable"]:
            log(f"  {lab:<16} {r['K_effective']:>5}   N/D (za malo zastosowalnych podciagow)")
            continue
        log(f"  {lab:<16} {r['K_effective']:>5} {r['proportion']:>10.4f} {r['prop_low']:>10.4f} "
            f"{'PASS' if r['prop_ok'] else 'FAIL':>6} {r['uniformity_p']:>9.4f} "
            f"{'PASS' if r['uniformity_ok'] else 'FAIL':>6}")


def run_module5(processed):
    hdr("MODUL 4/5: bateria 12 testow NIST SP 800-22 + analiza wielosekwencyjna (QKD BB84)")
    raw_1m = processed["raw"][:N_RAW_SINGLE] if len(processed["raw"]) >= N_RAW_SINGLE else processed["raw"]
    datasets = [
        ("QKD surowy (1M)", raw_1m),
        ("QKD Von Neumann", processed["vn"]),
        ("QKD XOR-folding", processed["xor"]),
        ("QKD SHA-256", processed["sha"]),
    ]
    single, summary = {}, {}
    for name, bits in datasets:
        t = time.time()
        res = run_battery(bits)
        single[name] = {"n_bits": len(bits), "results": res}
        npass, ntot = print_battery(name, res, len(bits))
        summary[name] = {"passed": int(npass), "total": int(ntot)}
        log(f"  (czas: {time.time() - t:.1f} s)")

    multi = {}
    for name, bits, nsub in (
        ("QKD surowy (po PA)", processed["raw"], N_SUB_RAW),
        ("QKD XOR-folding", processed["xor"], N_SUB_XOR),
    ):
        t = time.time()
        out, used = multi_sequence(bits, K_SEQ, nsub)
        multi[name] = {"n_sub": used, "results": out}
        print_multi(name, out, used)
        log(f"  (czas: {time.time() - t:.1f} s)")
    return single, multi, summary, datasets


# ----------------------------------------------------------------------------
# MODUL 6: Wizualizacja, tabele CSV/LaTeX/JSON i eksport ziarna dla PQC/AES
# ----------------------------------------------------------------------------
def acf(x, maxlag):
    x = x - x.mean()
    d = float(np.dot(x, x))
    return np.array([float(np.dot(x[:-k], x[k:])) / d for k in range(1, maxlag + 1)])


def ccf(x1, x2, maxlag):
    x1, x2 = x1 - x1.mean(), x2 - x2.mean()
    n = min(len(x1), len(x2))
    x1, x2 = x1[:n], x2[:n]
    d = math.sqrt(float(np.dot(x1, x1)) * float(np.dot(x2, x2)))
    lags = np.arange(-maxlag, maxlag + 1)
    vals = []
    for L in lags:
        if L >= 0:
            vals.append(float(np.dot(x1[: n - L], x2[L:])) / d)
        else:
            vals.append(float(np.dot(x1[-L:], x2[: n + L])) / d)
    return lags, np.array(vals)


def plot_patterns(processed, fname):
    fig, axes = plt.subplots(3, 1, figsize=(10, 11))
    methods = [
        ("raw", "QKD surowy (po PA)"),
        ("vn", "Von Neumann"),
        ("xor", "XOR-folding"),
        ("sha", "SHA-256"),
    ]
    for r, m in enumerate((1, 2, 3)):
        ax = axes[r]
        labels = [format(i, f"0{m}b") for i in range(2 ** m)]
        x = np.arange(2 ** m)
        w = 0.20
        for j, (key, lab) in enumerate(methods):
            bits = processed[key]
            if len(bits) >= m * 100:
                p = pattern_stats(bits, m)["p"]
                ax.bar(x + (j - 1.5) * w, p, w, label=lab)
        ax.axhline(1.0 / 2 ** m, color="k", ls="--", lw=1, label=f"idealny 1/{2 ** m}")
        ax.set_xticks(x)
        ax.set_xticklabels(labels)
        ax.set_title(f"QKD BB84 (Clavis II) - rozklad wzorcow {m}-bitowych")
        ax.set_xlabel("Wzorzec")
        ax.set_ylabel("Czestosc wzgledna")
        ax.legend(fontsize=8, ncol=3)
    fig.suptitle("QKD BB84 (Clavis II, 6,632 km): rozklad wzorcow bitowych", fontsize=13)
    fig.tight_layout()
    fig.savefig(fname, dpi=DPI)
    plt.close(fig)


def plot_pvalues(single, fname):
    labels = []
    for ds in single.values():
        for e in ds["results"].values():
            if e["applicable"]:
                for lab in e["ps"]:
                    if lab not in labels:
                        labels.append(lab)
    styles = {
        "QKD surowy (1M)": ("o", "tab:blue"),
        "QKD Von Neumann": ("s", "tab:orange"),
        "QKD XOR-folding": ("^", "tab:green"),
        "QKD SHA-256": ("D", "tab:purple"),
    }
    fig, ax = plt.subplots(figsize=(14, 6.5))
    names = list(single.keys())
    for k, nm in enumerate(names):
        mk, col = styles.get(nm, ("o", "tab:gray"))
        xs, ys = [], []
        for i, lab in enumerate(labels):
            for e in single[nm]["results"].values():
                if e["applicable"] and lab in e["ps"]:
                    xs.append(i + (k - (len(names) - 1) / 2.0) * 0.16)
                    ys.append(max(e["ps"][lab], 1e-6))
        ax.scatter(xs, ys, marker=mk, color=col, s=60,
                   edgecolor="k", linewidth=0.4, label=nm)
    ax.axhline(ALPHA, color="red", ls="--", lw=1.5, label=f"prog alpha = {ALPHA}")
    ax.set_yscale("log")
    ax.set_ylim(5e-7, 1.5)
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels, rotation=45, ha="right")
    ax.set_ylabel("Wartosc p (skala logarytmiczna)")
    ax.set_title("Testy NIST SP 800-22: wartosci p dla klucza QKD BB84 (Clavis II)")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=9, ncol=2, loc="lower right")
    fig.tight_layout()
    fig.savefig(fname, dpi=DPI)
    plt.close(fig)


def plot_autocorr(qkd_bits, fname):
    n = len(qkd_bits)
    x = 2.0 * qkd_bits.astype(np.float64) - 1.0
    maxlag = 50
    a_full = acf(x, maxlag)
    band_full = 1.96 / math.sqrt(n)

    half = n // 2
    lags, cc = ccf(x[:half], x[half:2 * half], maxlag)
    band_half = 1.96 / math.sqrt(half)

    fig, axes = plt.subplots(2, 1, figsize=(12, 8.5))
    k = np.arange(1, maxlag + 1)
    ax = axes[0]
    ax.bar(k, a_full, 0.7, color="tab:blue", label="Klucz QKD BB84 (caly ciag)")
    ax.axhline(band_full, color="r", ls="--", lw=1, label="95% przedzial dla szumu bialego")
    ax.axhline(-band_full, color="r", ls="--", lw=1)
    ax.set_xlabel("Opoznienie (lag)")
    ax.set_ylabel("Autokorelacja")
    ax.set_title("Funkcja autokorelacji klucza QKD BB84, lag 1-50")
    ax.legend()

    ax = axes[1]
    ax.bar(lags, cc, 0.8, color="tab:green", label="Korelacja wzajemna: 1. polowa vs 2. polowa klucza")
    ax.axhline(band_half, color="r", ls="--", lw=1, label="95% przedzial")
    ax.axhline(-band_half, color="r", ls="--", lw=1)
    ax.set_xlabel("Opoznienie (lag)")
    ax.set_ylabel("Korelacja wzajemna")
    ax.set_title("Korelacja wzajemna miedzy polowami ciagu QKD (kontrola miedzycyklowa), lag -50..50")
    ax.legend()

    fig.tight_layout()
    fig.savefig(fname, dpi=DPI)
    plt.close(fig)
    return {
        "acf_qkd": a_full.tolist(),
        "band_95_acf": band_full,
        "acf_outside_band": int(np.sum(np.abs(a_full) > band_full)),
        "ccf_lags": lags.tolist(),
        "ccf_halves": cc.tolist(),
        "band_95_ccf": band_half,
        "ccf_outside_band": int(np.sum(np.abs(cc) > band_half)),
    }


def write_csv(single, multi, fname):
    fields = [
        "typ", "zbior", "test", "etykieta", "n_bits", "p_value", "alpha", "wynik", "uwagi",
        "K_eff", "n_sub", "proporcja", "dolna_granica", "wynik_proporcji",
        "p_jednorodnosci", "wynik_jednorodnosci",
    ]
    with open(fname, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=fields, restval="")
        w.writeheader()
        for ds, d in single.items():
            for name, e in d["results"].items():
                if not e["ps"]:
                    w.writerow({
                        "typ": "pojedynczy", "zbior": ds, "test": name,
                        "n_bits": d["n_bits"], "wynik": "N/D", "uwagi": e["note"],
                    })
                for lab, p in e["ps"].items():
                    w.writerow({
                        "typ": "pojedynczy", "zbior": ds, "test": name, "etykieta": lab,
                        "n_bits": d["n_bits"], "p_value": f"{p:.8g}", "alpha": ALPHA,
                        "wynik": status(e, p), "uwagi": e["note"],
                    })
        for ds, d in multi.items():
            for lab, r in d["results"].items():
                row = {
                    "typ": "wielosekwencyjny", "zbior": ds, "test": r["test"],
                    "etykieta": lab, "alpha": ALPHA, "K_eff": r["K_effective"],
                }
                if r["applicable"]:
                    row.update({
                        "n_sub": r["n_sub"], "proporcja": f"{r['proportion']:.4f}",
                        "dolna_granica": f"{r['prop_low']:.4f}",
                        "wynik_proporcji": "PASS" if r["prop_ok"] else "FAIL",
                        "p_jednorodnosci": f"{r['uniformity_p']:.6g}",
                        "wynik_jednorodnosci": "PASS" if r["uniformity_ok"] else "FAIL",
                    })
                else:
                    row["wynik"] = "N/D"
                w.writerow(row)


def write_latex(single, fname):
    names = list(single.keys())
    labels = []
    for ds in single.values():
        for e in ds["results"].values():
            for lab in e["ps"]:
                if lab not in labels:
                    labels.append(lab)
    head = {
        "QKD surowy (1M)": "QKD surowy (PA)",
        "QKD Von Neumann": "QKD vN",
        "QKD XOR-folding": "QKD XOR",
        "QKD SHA-256": "QKD SHA-256",
    }
    lines = [
        "% Wymaga pakietu booktabs",
        "\\begin{table}[htbp]", "\\centering", "\\small",
        "\\begin{tabular}{l" + "r" * len(names) + "}", "\\toprule",
        "Test & " + " & ".join(head.get(n, n) for n in names) + " \\\\", "\\midrule",
    ]
    for lab in labels:
        cells = []
        for nm in names:
            val = "--"
            for e in single[nm]["results"].values():
                if lab in e["ps"] and e["applicable"]:
                    p = e["ps"][lab]
                    val = f"{p:.4f}"
                    if p < ALPHA:
                        val = "\\textbf{" + val + "}"
            cells.append(val)
        lines.append(lab + " & " + " & ".join(cells) + " \\\\")
    lines += [
        "\\bottomrule", "\\end{tabular}",
        "\\caption{Wyniki testów NIST SP 800-22 dla klucza QKD BB84 (Clavis II, szpula 6{,}632~km; "
        "wartości $p$; pogrubione: $p<0{,}01$; -- : test nie ma zastosowania dla danej długości ciągu).}",
        "\\label{tab:qkd_nist}", "\\end{table}",
    ]
    with open(fname, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")


def export_qkd_materials(processed):
    """
    Eksportuje gotowe ziarno 512-bitowe (64 B hex) bezposrednio z klucza QKD
    (juz po wzmocnieniu prywatnosci macierza Toeplitza w Clavis II)
    oraz pelny plik po dodatkowym kondycjonowaniu SHA-256 (do porownania z EQRNG).
    """
    raw_bits = processed["raw"]
    if len(raw_bits) < 512:
        raise ValueError("Za malo bitow do wyeksportowania ziarna 512-bitowego.")
    raw_bytes = np.packbits(raw_bits[: (len(raw_bits) // 8) * 8]).tobytes()
    seed_hex = raw_bytes[:64].hex()
    with open("qkd_seed_pqc.hex", "w", encoding="utf-8") as f:
        f.write(seed_hex + "\n")

    sha_bits = processed["sha"]
    sha_bytes = np.packbits(sha_bits).tobytes()
    with open("qkd_sha256_key.bin", "wb") as f:
        f.write(sha_bytes)

    return {
        "raw_key_bytes": len(raw_bytes),
        "raw_key_sha256": hashlib.sha256(raw_bytes).hexdigest(),
        "seed_pqc_hex_file": "qkd_seed_pqc.hex",
        "seed_hex_length_chars": len(seed_hex),
        "sha256_key_bytes": len(sha_bytes),
        "sha256_key_file_sha256": hashlib.sha256(sha_bytes).hexdigest(),
    }


DISCLAIMER = (
    "Wynik testow statystycznych (NIST SP 800-22) oznacza brak wykrytych odstepstw od losowosci "
    "w badanej probce; nie zastepuje dowodu bezpieczenstwa fizycznego protokolu BB84. "
    "Klucz z urzadzenia Clavis II przeszedl korekcje bledow Cascade oraz wzmocnienie prywatnosci "
    "macierza Toeplitza (Privacy Amplification), a jego bezpieczne wykorzystanie w komunikacji "
    "wymaga jednorazowego zuzycia bitow (model fail-closed) i zachowania poufnosci nosnika."
)


def run_module6(processed, single, multi, summary, m1, m2, m3, qkd_bits):
    hdr("MODUL 6: wykresy, raporty (CSV, JSON, LaTeX) i eksport ziarna PQC")
    plot_patterns(processed, "qkd_stage2_patterns.png")
    log("  zapisano qkd_stage2_patterns.png")
    plot_pvalues(single, "qkd_stage2_nist_pvalues.png")
    log("  zapisano qkd_stage2_nist_pvalues.png")
    corr = plot_autocorr(qkd_bits, "qkd_stage2_autocorr.png")
    log("  zapisano qkd_stage2_autocorr.png")
    write_csv(single, multi, "qkd_stage2_results.csv")
    log("  zapisano qkd_stage2_results.csv")
    write_latex(single, "qkd_stage2_table.tex")
    log("  zapisano qkd_stage2_table.tex")
    key_info = export_qkd_materials(processed)
    log("  zapisano qkd_seed_pqc.hex (64 B = 512 b z klucza QKD) oraz qkd_sha256_key.bin")

    m2_json = {
        str(m): ({k: v for k, v in d.items() if k != "p"} | ({"p": d["p"]} if m <= 4 else {}))
        for m, d in m2.items()
    }
    report = {
        "meta": {
            "generated": datetime.datetime.now().isoformat(timespec="seconds"),
            "source": "ID Quantique Clavis II (BB84, 6.632 km)",
            "alpha": ALPHA,
            "runtime_s": round(time.time() - T0, 1),
        },
        "module1": m1,
        "module2": m2_json,
        "module3_table": m3,
        "nist_single": single,
        "nist_summary": summary,
        "nist_multi": multi,
        "correlation": corr,
        "key_export": key_info,
        "disclaimer": DISCLAIMER,
    }
    with open("qkd_stage2_report.json", "w", encoding="utf-8") as f:
        json.dump(report, f, ensure_ascii=False, indent=2, default=json_default)
    log("  zapisano qkd_stage2_report.json")
    log("\n  UWAGA: " + DISCLAIMER)


# ----------------------------------------------------------------------------
# Funkcja glowna
# ----------------------------------------------------------------------------
def parse_args():
    ap = argparse.ArgumentParser(description="Walidacja i testy NIST SP 800-22 dla klucza QKD (Clavis II).")
    ap.add_argument("--key", default=FILES_DEFAULT["key"], help="Sciezka do pliku klucza (.bin lub .txt)")
    ap.add_argument("--ids", default=FILES_DEFAULT["ids"], help="Opcjonalna sciezka do pliku KeyID")
    ap.add_argument("--rawlogs", default=FILES_DEFAULT["rawlogs"], help="Opcjonalna sciezka do pliku rawlogs")
    ap.add_argument("--demo", action="store_true", help="Uruchom test skryptu na syntetycznym ciagu 1 050 112 bitow")
    return ap.parse_args()


def main():
    args = parse_args()
    hdr("QKD (Clavis II / BB84) - walidacja, entropia i certyfikacja NIST SP 800-22")
    if args.demo:
        log("[TRYB DEMO] Syntetyczny ciag 1 050 112 bitow (symulacja klucza QKD po Privacy Amplification).")
        rng = np.random.default_rng(20261204)
        qkd_bits = rng.integers(0, 2, size=1_050_112, dtype=np.uint8)
        n_bytes = len(qkd_bits) // 8
        file_sha = hashlib.sha256(np.packbits(qkd_bits).tobytes()).hexdigest()
        ids_path = None
        rawlogs_path = None
    else:
        qkd_bits, n_bytes, file_sha = load_qkd_bits(args.key)
        ids_path = args.ids
        rawlogs_path = args.rawlogs
    log(f"Wczytano klucz QKD: {len(qkd_bits)} bitow ({n_bytes} bajtow)")

    m1 = run_module1(qkd_bits, n_bytes, file_sha, ids_path, rawlogs_path)
    m2 = run_module2(qkd_bits)
    processed, m3 = run_module3(qkd_bits)
    single, multi, summary, _ = run_module5(processed)
    run_module6(processed, single, multi, summary, m1, m2, m3, qkd_bits)
    hdr(f"GOTOWE. Calkowity czas: {time.time() - T0:.1f} s")


if __name__ == "__main__":
    main()