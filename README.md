# QKD BB84 (ID Quantique Clavis II) – Key Acquisition, Validation & Statistical Analysis

[Polski](#polski) | [English](#english)

---

## Polski

Repozytorium zawiera fizyczny materiał kluczowy pozyskany w eksperymencie optycznej dystrybucji klucza (protokół **BB84**, szpula światłowodu jednomodowego **6,632 km**, tłumienie ok. 3 dB) na komercyjnym systemie **ID Quantique Clavis II** w Narodowym Laboratorium Technologii Kwantowych Politechniki Wrocławskiej (NLTK PWr), wraz ze skryptami akwizycji i walidacji oraz pełnymi wynikami analizy entropii, korelacji i testów statystycznych **NIST SP 800-22**.

### Struktura plików

#### Skrypty
- **`dump_key.py`** – lekki skrypt akwizycyjny w języku Python (wyłącznie biblioteka standardowa, kompatybilny ze starszym środowiskiem stacji roboczej Boba). Komunikuje się lokalnie po UDP (`127.0.0.1:5323`) z usługą *Key Manager* działającą w trybie `QKDSequence`, implementując 29-bajtowy binarny protokół zapytań z niestandardową sumą kontrolną CRC-32/BZIP2 (`poly = 0x04C11DB7`) oraz walidację 62-bajtowych odpowiedzi. Pobiera paczki po 256 bitów (32 B) z ulotnego bufora RAM aż do osiągnięcia zadanego celu (domyślnie 1 050 000 bitów), obsługuje puste cykle oczekiwania na kolejne destylacje, bezpieczne przerywanie (`Ctrl+C`) oraz tryb autotestu (`--test`), zapisując surowe bajty do `klucz_qkd_1M.bin` i listę 64-bitowych `KeyID` do `klucz_qkd_1M_ids.txt`.
- **`qkd_stage2.py`** – główny skrypt walidacyjny w języku Python. Wczytuje binarny ciąg klucza, weryfikuje unikalność identyfikatorów paczek `KeyID` oraz telemetrię sesji z pliku `rawlogs`, oblicza entropię Shannona, min-entropię i funkcje korelacji (ACF/CCF), porównuje wariant wyjściowy (po wbudowanym *Privacy Amplification*) z dodatkowym debiasingiem (korektor von Neumanna, XOR-folding 2:1), uruchamia baterię 12 testów **NIST SP 800-22** (test pojedynczy 1M bitów + analiza wielosekwencyjna K = 100) oraz eksportuje wykresy, tabele i ziarno PQC.

#### Dane wejściowe (akwizycja na Clavis II)
- **`klucz_qkd_1M.bin`** – binarny plik z fizycznym kluczem QKD (**1 050 112 bitów = 131 264 bajty**, ok. 128,2 KiB; 4 102 paczki po 256 bitów), pobrany skryptem `dump_key.py` z pamięci RAM usługi *Key Manager* (port UDP `5323`) po wbudowanym wzmocnieniu prywatności macierzą Toeplitza.
- **`klucz_qkd_1M_ids.txt`** – rejestr 4 102 unikalnych, 64-bitowych identyfikatorów `KeyID` z 8 kolejnych cykli destylacji (potwierdzenie braku duplikatów).
- **`rawlogs_20261204_klucz`** – pełny log telemetrii sesji `QKDSequence` (kalibracja, widzialność interferometru, QBER, SKR, statystyki przesiewania i wzmocnienia prywatności).

#### Wygenerowany materiał kryptograficzny
- **`qkd_seed_pqc.hex`** – wyeksportowane 512-bitowe ziarno entropii (64 bajty w zapisie szesnastkowym) pobrane bezpośrednio z `klucz_qkd_1M.bin`, gotowe do zasilenia algorytmów postkwantowych (np. ML-KEM-768).

#### Raporty i tabele wynikowe
- **`qkd_stage2_report.json`** – zbiorczy raport JSON ze wszystkimi wynikami analizy (integralność, podsumowanie `rawlogs`, entropia dla m ∈ {1, 2, 3, 4, 8}, korelacje, p-wartości NIST).
- **`qkd_stage2_results.csv`** – pełne zestawienie wyników testów NIST SP 800-22 (α = 0,01) dla przebiegów pojedynczych oraz analizy wielosekwencyjnej (K = 100).
- **`qkd_stage2_table.tex`** – gotowa tabela w formacie LaTeX (pakiet `booktabs`) z wartościami p testów pojedynczych NIST SP 800-22.

#### Wykresy (300 DPI)
- **`qkd_stage2_patterns.png`** – rozkład częstości wzorców 1-, 2- i 3-bitowych dla klucza QKD (po PA) oraz wariantów po dodatkowym przetwarzaniu.
- **`qkd_stage2_autocorr.png`** – funkcja autokorelacji całego ciągu (lag 1–50) oraz korelacja wzajemna pierwszej i drugiej połowy klucza (lag -50..50) z 95-procentowym pasmem ufności.
- **`qkd_stage2_nist_pvalues.png`** – wykres wartości p testów pojedynczych NIST SP 800-22 w skali logarytmicznej z progiem istotności α = 0,01.

---

### Wyniki eksperymentu

#### 1. Parametry kalibracji i sesji BB84 (`rawlogs_20261204_klucz`)

| Parametr | Wartość eksperymentalna |
| :--- | :--- |
| Architektura i protokół | Dwukierunkowa *Plug & Play* (interferometr Macha–Zehndera), BB84 (WCP, λ = 1310 nm) |
| Zmierzona długość światłowodu | 6 631 m (szpula 6,632 km, tłumienie ~3 dB) |
| Temperatura detektorów APD (Bob) / moc lasera | -49,93 °C / -13,88 dBm |
| Zliczenia ciemne detektorów | D1: 3,73 × 10⁻⁵ / bramkę, D2: 1,17 × 10⁻⁵ / bramkę |
| Widzialność interferometru (S1–S4) | 99,21% / 99,15% / 98,91% / 98,92% (średnia: **99,05%**) |
| Czas sesji / udane cykle destylacji | ~85 min / **8 z 8 (100% `Succeeded`)** |
| Bity przesiane (*sifted*) / bity tajne łącznie | 6 217 948 / 2 310 633 bitów |
| Współczynnik błędów kwantowych (**QBER**) | Średnia: **1,53%** (zakres: 1,43% – 1,61%; próg Shora–Preskilla: ~11%) |
| Średnia szybkość generacji klucza (**SKR**) | **423,1 bit/s** |
| Zgrany materiał kluczowy (`klucz_qkd_1M.bin`) | **1 050 112 bitów (131 264 B)** = 4 102 unikalne paczki (0 duplikatów `KeyID`) |
| Równowartość operacyjna puli | 4 102 klucze sesyjne AES-256 lub 2 051 ziaren 512-bitowych PQC |
| Efekt *Privacy Amplification* (macierz Toeplitza) | Udział `1` przed PA (asymetria APD): **46,19%** (42,53–47,33%) → po PA: **49,95%** (49,57–50,06%) |

#### 2. Integralność, entropia i korelacje (`klucz_qkd_1M.bin`)

- **Bilans globalny:** 50,032% zer, 49,968% jedynek (bias ε = -0,032%).
- **Niezależność wewnętrzna:**
  - 1. połowa vs 2. połowa (525 056 bitów): odległość Hamminga = **0,4990**, Pearson r = +0,0021, I(X; Y) = 3,05 × 10⁻⁶ bit, p = 0,1362.
  - Paczki parzyste vs nieparzyste: odległość Hamminga = **0,4998**, Pearson r = +0,0004, I(X; Y) = 9,23 × 10⁻⁸ bit, p = 0,7955.
- **Autokorelacja i korelacja wzajemna (szum biały):** poza 95% pasmem ufności wypadły dokładnie **3 z 50** opóźnień ACF (±0,00191; oczekiwane 2,5) oraz **5 ze 101** opóźnień CCF między połowami klucza (±0,00270; oczekiwane 5,05).

| Długość bloku m | Liczba bloków | Entropia Shannona H₁ [bit/bit] | Min-entropia H∞ [bit/bit] | RMSE vs rozkład idealny | p (χ²) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 1 | 1 050 112 | 0,9999997 | 0,999088 | 3,16 × 10⁻⁴ | 0,5170 |
| 2 | 525 056 | 0,9999996 | 0,998660 | 2,73 × 10⁻⁴ | 0,8904 |
| 3 | 350 037 | 0,9999928 | 0,996492 | 6,85 × 10⁻⁴ | 0,1611 |
| 4 | 262 528 | 0,9999858 | 0,995522 | 5,54 × 10⁻⁴ | 0,1502 |
| 8 | 131 264 | 0,9998278 | 0,979651 | 1,70 × 10⁻⁴ | 0,5858 |

#### 3. Wyniki testów statystycznych NIST SP 800-22 (α = 0,01)

Bezpośrednie wyjście z systemu Clavis II (po wbudowanym wzmocnieniu prywatności) zaliczyło **100% wszystkich zastosowalnych testów** — zarówno w teście pojedynczym na 1 000 000 bitów (średnia p = 0,5892, min. p = 0,1146), jak i w analizie wielosekwencyjnej na K = 100 podciągach po 10 000 bitów (próg proporcji ≥ 0,9602, próg jednorodności p ≥ 0,0001).

| Test NIST SP 800-22 | QKD surowy (1M, po PA) | QKD Von Neumann (262k) | QKD XOR-folding (525k) | Wielosekw. QKD surowy (prop. / p jedn.) | Wielosekw. QKD XOR (prop. / p jedn.) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| Frequency (Monobit) | 0,5961 | 0,8851 | 0,6668 | 1,00 / 0,8514 | 1,00 / 0,6579 |
| Block Frequency (M=128) | 0,1160 | 0,9985 | 0,2167 | 0,98 / 0,2493 | 1,00 / 0,5141 |
| Runs | 0,1146 | 0,0185 | 0,6670 | 1,00 / 0,1453 | 1,00 / 0,3505 |
| Longest Run of Ones | 0,2648 | 0,4743 | 0,5371 | 1,00 / 0,1453 | 0,98 / 0,6163 |
| Binary Matrix Rank | 0,7584 | 0,9207 | 0,7374 | — | — |
| DFT (Spectral) | 0,6398 | 0,5580 | 0,4368 | 0,99 / 0,2133 | 0,97 / 0,0167 |
| Non-overlapping Template | 0,4164 | 0,0500 | 0,6262 | 1,00 / 0,8514 | 0,98 / 0,7792 |
| Overlapping Template | 0,8820 | 0,4601 | 0,2842 | — | — |
| Serial (p1 / p2) | 0,8567 / 0,8612 | 0,4292 / 0,4039 | 0,8781 / 0,8658 | 0,97 / 0,3669 ; 1,00 / 0,3191 | 1,00 / 0,7598 ; 1,00 / 0,6787 |
| Approximate Entropy | 0,9143 | 0,1412 | 0,6335 | 0,97 / 0,6371 | 1,00 / 0,5341 |
| Cumulative Sums (F / B) | 0,3918 / 0,8470 | 0,4547 / 0,3533 | 0,4280 / 0,8045 | 1,00 / 0,4373 ; 1,00 / 0,9643 | 1,00 / 0,6787 ; 1,00 / 0,0220 |
| Random Excursions Var. | N/D (J = 2) | N/D (J = 100) | N/D (J = 70) | — | — |
| **Wynik zbiorczy** | **13/13 PASS** | **13/13 PASS** | **13/13 PASS** | **11/11 PASS (śr. 0,9918)** | **11/11 PASS (śr. 0,9936)** |

*Uwaga: Test Random Excursions Variant wymaga J ≥ 500 powrotów błądzenia losowego do zera; mniejsza liczba cykli w pojedynczej realizacji wynika z prawa arcusa sinusa przy zachowanym balansie globalnym (Frequency p = 0,5961).*

#### 4. Główne wnioski
- Wbudowana w Clavis II faza *Privacy Amplification* (macierz Toeplitza) całkowicie niweluje sprzętową asymetrię detektorów APD (46,19% → 49,95% jedynek), dzięki czemu dodatkowy stratny debiasing (korektor von Neumanna tracący ~75% bitów lub XOR-folding tracący 50%) jest zbędny.
- Pozytywny wynik testów NIST SP 800-22 potwierdza brak wykrywalnych anomalii statystycznych, ale w zamkniętych systemach *device-dependent* (w tym przy niejawnych modułach losowania baz Quantis QRNG, por. Petrov et al., 2022) nie zastępuje audytu fizycznego źródła losowości.

### Uruchomienie

#### 1. Akwizycja klucza na stacji roboczej Boba (przy działającym `QKDSequence.sh`)
Nie wymaga zewnętrznych bibliotek (wyłącznie standardowa biblioteka Pythona):

```bash
# Weryfikacja sumy kontrolnej CRC-32 i rozmiaru pakietu (29 B)
python dump_key.py --test

# Domyślny zrzut 1 050 000 bitów do klucz_qkd_1M.bin + klucz_qkd_1M_ids.txt
python dump_key.py

# Opcjonalnie z własną ścieżką wyjściową i docelową liczbą bitów
python dump_key.py sciezka/klucz.bin 1200000
```

#### 2. Analiza entropii i testy NIST SP 800-22
Wymagane pakiety Python 3: `numpy`, `scipy`, `matplotlib`.

```bash
python qkd_stage2.py
```

Opcjonalnie ze wskazaniem własnych ścieżek lub w trybie testowym:

```bash
python qkd_stage2.py --key klucz_qkd_1M.bin --ids klucz_qkd_1M_ids.txt --rawlogs rawlogs_20261204_klucz
python qkd_stage2.py --demo
```

---

## English

This repository contains the physical secret key material acquired during an optical Quantum Key Distribution experiment (**BB84** protocol, **6.632 km** single-mode fiber spool, ~3 dB attenuation) on a commercial **ID Quantique Clavis II** system at the National Laboratory for Quantum Technologies, Wrocław University of Science and Technology (NLTK PWr), along with the acquisition and validation scripts and full entropy, correlation, and **NIST SP 800-22** statistical test results.

### Repository Structure

#### Scripts
- **`dump_key.py`** – lightweight Python key-acquisition client (standard library only, compatible with the legacy Bob workstation environment). Communicates locally over UDP (`127.0.0.1:5323`) with the Clavis II *Key Manager* during `QKDSequence`, implementing the 29-byte binary request protocol with a custom CRC-32/BZIP2 checksum (`poly = 0x04C11DB7`) and 62-byte response verification. Fetches 256-bit (32-byte) key packets from the volatile RAM buffer until the target length is reached (default: 1,050,000 bits), handles empty-buffer waits between distillation cycles, graceful interruption (`Ctrl+C`), and self-testing (`--test`), saving raw bytes to `klucz_qkd_1M.bin` and 64-bit hex `KeyID`s to `klucz_qkd_1M_ids.txt`.
- **`qkd_stage2.py`** – main Python validation script. Loads the binary QKD key, verifies `KeyID` packet uniqueness and `rawlogs` session telemetry, computes Shannon entropy, min-entropy, and correlations (ACF/CCF), compares the post-PA output against additional debiasing extractors (von Neumann, 2:1 XOR-folding), executes a 12-test **NIST SP 800-22** suite (1 Mbit single-sequence + K = 100 multi-sequence analysis), and exports all plots, tables, and the PQC seed.

#### Input Data (Acquired from Clavis II)
- **`klucz_qkd_1M.bin`** – raw binary file containing the physical QKD secret key (**1,050,112 bits = 131,264 bytes**, ~128.2 KiB; 4,102 packets of 256 bits), dumped via `dump_key.py` from the *Key Manager* RAM buffer (UDP port `5323`) after built-in Toeplitz-matrix Privacy Amplification.
- **`klucz_qkd_1M_ids.txt`** – log of 4,102 unique 64-bit `KeyID` packet identifiers across 8 consecutive distillation cycles (confirming zero duplicates).
- **`rawlogs_20261204_klucz`** – complete `QKDSequence` telemetry log (calibration metrics, interferometer visibility, QBER, SKR, sifting and Privacy Amplification statistics).

#### Exported Cryptographic Material
- **`qkd_seed_pqc.hex`** – exported 512-bit entropy seed (64 bytes in hexadecimal format) extracted directly from `klucz_qkd_1M.bin`, ready to seed post-quantum algorithms (e.g., ML-KEM-768).

#### Reports & Output Tables
- **`qkd_stage2_report.json`** – comprehensive JSON report with all validation outputs (integrity checks, `rawlogs` summary, entropy for m ∈ {1, 2, 3, 4, 8}, correlations, NIST p-values).
- **`qkd_stage2_results.csv`** – full CSV summary of NIST SP 800-22 results (α = 0.01) for single-sequence and multi-sequence (K = 100) runs.
- **`qkd_stage2_table.tex`** – publication-ready LaTeX table (`booktabs`) listing single-sequence NIST SP 800-22 p-values.

#### Plots (300 DPI)
- **`qkd_stage2_patterns.png`** – frequency distribution of 1-, 2-, and 3-bit patterns for the raw QKD key (post-PA) and additionally processed variants.
- **`qkd_stage2_autocorr.png`** – full-sequence autocorrelation function (lag 1–50) and cross-correlation between the first and second halves of the key (lag -50..50) with 95% confidence bounds.
- **`qkd_stage2_nist_pvalues.png`** – log-scale scatter plot of single-sequence NIST SP 800-22 p-values with the α = 0.01 significance threshold.

---

### Experimental Results

#### 1. Calibration & BB84 Session Parameters (`rawlogs_20261204_klucz`)

| Parameter | Experimental Value |
| :--- | :--- |
| Architecture & protocol | Two-way *Plug & Play* (Mach–Zehnder interferometer), BB84 (WCP, λ = 1310 nm) |
| Measured fiber length | 6,631 m (6.632 km spool, ~3 dB attenuation) |
| Bob APD temperature / laser power | -49.93 °C / -13.88 dBm |
| Detector dark count probability | D1: 3.73 × 10⁻⁵ / gate, D2: 1.17 × 10⁻⁵ / gate |
| Interferometer visibility (S1–S4) | 99.21% / 99.15% / 98.91% / 98.92% (mean: **99.05%**) |
| Session duration / successful cycles | ~85 min / **8 of 8 (100% `Succeeded`)** |
| Total sifted bits / distilled secret bits | 6,217,948 / 2,310,633 bits |
| Quantum Bit Error Rate (**QBER**) | Mean: **1.53%** (range: 1.43% – 1.61%; Shor–Preskill bound: ~11%) |
| Mean Secret Key Rate (**SKR**) | **423.1 bit/s** |
| Acquired key material (`klucz_qkd_1M.bin`) | **1,050,112 bits (131,264 B)** = 4,102 unique packets (0 duplicate `KeyID`s) |
| Operational key capacity | 4,102 AES-256 session keys or 2,051 512-bit PQC seeds |
| Privacy Amplification effect (Toeplitz) | Fraction of `1`s before PA (APD asymmetry): **46.19%** (42.53–47.33%) → post-PA: **49.95%** (49.57–50.06%) |

#### 2. Integrity, Entropy & Correlations (`klucz_qkd_1M.bin`)

- **Global bit balance:** 50.032% zeros, 49.968% ones (bias ε = -0.032%).
- **Internal independence:**
  - 1st half vs 2nd half (525,056 bits): Hamming distance = **0.4990**, Pearson r = +0.0021, I(X; Y) = 3.05 × 10⁻⁶ bit, p = 0.1362.
  - Even vs odd packets: Hamming distance = **0.4998**, Pearson r = +0.0004, I(X; Y) = 9.23 × 10⁻⁸ bit, p = 0.7955.
- **Autocorrelation & cross-correlation (white noise):** exactly **3 of 50** ACF lags fell outside the 95% confidence band (±0.00191; expected 2.5) and **5 of 101** CCF lags between key halves (±0.00270; expected 5.05).

| Block length m | Number of blocks | Shannon entropy H₁ [bit/bit] | Min-entropy H∞ [bit/bit] | RMSE vs ideal | p (χ²) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 1 | 1,050,112 | 0.9999997 | 0.999088 | 3.16 × 10⁻⁴ | 0.5170 |
| 2 | 525,056 | 0.9999996 | 0.998660 | 2.73 × 10⁻⁴ | 0.8904 |
| 3 | 350,037 | 0.9999928 | 0.996492 | 6.85 × 10⁻⁴ | 0.1611 |
| 4 | 262,528 | 0.9999858 | 0.995522 | 5.54 × 10⁻⁴ | 0.1502 |
| 8 | 131,264 | 0.9998278 | 0.979651 | 1.70 × 10⁻⁴ | 0.5858 |

#### 3. NIST SP 800-22 Statistical Test Results (α = 0.01)

The direct Clavis II output (after built-in Privacy Amplification) passed **100% of all applicable tests** — both in the 1,000,000-bit single-sequence run (mean p = 0.5892, min p = 0.1146) and in the multi-sequence analysis over K = 100 subsequences of 10,000 bits (proportion threshold ≥ 0.9602, uniformity threshold p ≥ 0.0001).

| NIST SP 800-22 Test | Raw QKD (1M, post-PA) | QKD Von Neumann (262k) | QKD XOR-folding (525k) | Multi-seq Raw QKD (prop. / p unif.) | Multi-seq XOR QKD (prop. / p unif.) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| Frequency (Monobit) | 0.5961 | 0.8851 | 0.6668 | 1.00 / 0.8514 | 1.00 / 0.6579 |
| Block Frequency (M=128) | 0.1160 | 0.9985 | 0.2167 | 0.98 / 0.2493 | 1.00 / 0.5141 |
| Runs | 0.1146 | 0.0185 | 0.6670 | 1.00 / 0.1453 | 1.00 / 0.3505 |
| Longest Run of Ones | 0.2648 | 0.4743 | 0.5371 | 1.00 / 0.1453 | 0.98 / 0.6163 |
| Binary Matrix Rank | 0.7584 | 0.9207 | 0.7374 | — | — |
| DFT (Spectral) | 0.6398 | 0.5580 | 0.4368 | 0.99 / 0.2133 | 0.97 / 0.0167 |
| Non-overlapping Template | 0.4164 | 0.0500 | 0.6262 | 1.00 / 0.8514 | 0.98 / 0.7792 |
| Overlapping Template | 0.8820 | 0.4601 | 0.2842 | — | — |
| Serial (p1 / p2) | 0.8567 / 0.8612 | 0.4292 / 0.4039 | 0.8781 / 0.8658 | 0.97 / 0.3669 ; 1.00 / 0.3191 | 1.00 / 0.7598 ; 1.00 / 0.6787 |
| Approximate Entropy | 0.9143 | 0.1412 | 0.6335 | 0.97 / 0.6371 | 1.00 / 0.5341 |
| Cumulative Sums (F / B) | 0.3918 / 0.8470 | 0.4547 / 0.3533 | 0.4280 / 0.8045 | 1.00 / 0.4373 ; 1.00 / 0.9643 | 1.00 / 0.6787 ; 1.00 / 0.0220 |
| Random Excursions Var. | N/A (J = 2) | N/A (J = 100) | N/A (J = 70) | — | — |
| **Summary** | **13/13 PASS** | **13/13 PASS** | **13/13 PASS** | **11/11 PASS (mean 0.9918)** | **11/11 PASS (mean 0.9936)** |

*Note: Random Excursions Variant requires J ≥ 500 random-walk zero crossings; fewer crossings in a single realization follow the arcsine law while global balance remains sound (Frequency p = 0.5961).*

#### 4. Key Takeaways
- Clavis II's built-in Toeplitz-matrix Privacy Amplification completely eliminates raw APD efficiency asymmetry (46.19% → 49.95% ones), making additional lossy debiasing (von Neumann discarding ~75% of bits or XOR-folding discarding 50%) unnecessary.
- Passing NIST SP 800-22 confirms the absence of detectable statistical flaws, though in closed device-dependent systems (including black-box Quantis QRNG basis-selection modules, cf. Petrov et al., 2022) statistical testing alone does not replace hardware-level physical auditing.

### Usage

#### 1. Key acquisition on Bob's workstation (with `QKDSequence.sh` running)
No external dependencies required (Python standard library only):

```bash
# Verify CRC-32 checksum and 29-byte request packet format
python dump_key.py --test

# Default dump of 1,050,000 bits into klucz_qkd_1M.bin + klucz_qkd_1M_ids.txt
python dump_key.py

# Optional custom output path and target bit count
python dump_key.py path/to/key.bin 1200000
```

#### 2. Entropy analysis & NIST SP 800-22 validation
Required Python 3 packages: `numpy`, `scipy`, `matplotlib`.

```bash
python qkd_stage2.py
```

Optional custom file paths or synthetic demo mode:

```bash
python qkd_stage2.py --key klucz_qkd_1M.bin --ids klucz_qkd_1M_ids.txt --rawlogs rawlogs_20261204_klucz
python qkd_stage2.py --demo
```
