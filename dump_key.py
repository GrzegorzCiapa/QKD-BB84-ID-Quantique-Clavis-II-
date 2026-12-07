import os
import sys
import time
import random
import socket
import struct

HOST = "127.0.0.1"
PORT = 5323
KEY_LEN_BYTES = 32          # 32 bajty = 256 bitow (max w Clavis2)
TARGET_BITS = 1050000       # cel: ponad 1 000 000 bitow pod NIST
SOCKET_TIMEOUT = 1.0        # sekundy
EMPTY_WAIT = 3.0            # pauza gdy bufor RAM chwilowo pusty

ERR_MSGS = {
    1: "Brak kluczy w buforze (czekam na kolejny cykl destylacji...)",
    2: "KeyID nie istnieje",
    3: "Bledna dlugosc klucza",
    4: "Nieprawidlowe zadanie (sprawdzam inne device_id)",
}

def log(msg):
    sys.stdout.write(msg + "\n")
    sys.stdout.flush()

def build_crc32_table():
    poly = 0x04C11DB7
    table = []
    for i in range(256):
        entry = (i << 24) & 0xFFFFFFFF
        for _ in range(8):
            if entry & 0x80000000:
                entry = ((entry << 1) & 0xFFFFFFFF) ^ poly
            else:
                entry = (entry << 1) & 0xFFFFFFFF
        table.append(entry)
    return table

CRC_TABLE = build_crc32_table()

def crc32_idq(data):
    crc = 0xFFFFFFFF
    for b in struct.unpack("%dB" % len(data), data):
        idx = ((crc >> 24) ^ b) & 0xFF
        crc = ((crc << 8) & 0xFFFFFFFF) ^ CRC_TABLE[idx]
    return (crc ^ 0xFFFFFFFF) & 0xFFFFFFFF

def build_request(key_len, req_id, dev_id):
    body = struct.pack(
        ">BIIBIB10B",
        0,          # DATAGRAM_TYPE_REQUEST
        0,          # keyIDhw = 0 (nowy klucz)
        0,          # keyIDlw = 0 (nowy klucz)
        key_len,    # dlugosc w bajtach (16, 24 lub 32)
        req_id,     # losowe keyRequestID
        dev_id,     # requestingDeviceID
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0
    )
    return body + struct.pack(">I", crc32_idq(body))

def parse_response(data, expected_len, expected_rid, expected_dev):
    if len(data) != 62:
        return ("BAD_LEN", len(data), None, 0, 0)
    dtype, khw, klw, klen, rid, err, kslot, rdev, _, rcrc = struct.unpack(
        ">BIIBIB32sB10sI", data
    )
    calc_crc = crc32_idq(data[:58])
    if calc_crc != rcrc:
        return ("BAD_CRC", err, None, khw, klw)
    if err != 0:
        return ("ERR", err, None, khw, klw)
    if dtype != 1 or klen != expected_len or rid != expected_rid or rdev != expected_dev:
        return ("MISMATCH", err, None, khw, klw)
    key_bytes = kslot[32 - klen : 32]
    return ("OK", 0, key_bytes, khw, klw)

def self_test():
    check = crc32_idq(struct.pack("9B", 49, 50, 51, 52, 53, 54, 55, 56, 57))
    req = build_request(32, 0x12345678, 1)
    assert check == 0xFC891918, "CRC32 blad: %08X" % check
    assert len(req) == 29, "Dlugosc zadania != 29"
    log("SELF-TEST OK! CRC32=0x%08X, rozmiar pakietu=%d B" % (check, len(req)))

def main():
    if "--test" in sys.argv:
        self_test()
        return

    base_dir = os.path.dirname(os.path.abspath(__file__))
    out_path = os.path.join(base_dir, "klucz_qkd_1M.bin")
    ids_path = os.path.join(base_dir, "klucz_qkd_1M_ids.txt")
    target_bits = TARGET_BITS

    if len(sys.argv) >= 2:
        out_path = sys.argv[1]
        ids_path = out_path + ".ids.txt"
    if len(sys.argv) >= 3:
        target_bits = int(sys.argv[2])

    sock = socket.socket(socket.AF_INET, socket.SOCK_DGRAM)
    sock.settimeout(SOCKET_TIMEOUT)

    dev_id = 1
    total_bits = 0
    chunks = 0
    waiting_notified = False
    timeout_count = 0

    log("Start pobierania klucza z %s:%d -> %s (cel: %d bitow)" % (
        HOST, PORT, out_path, target_bits
    ))
    log("Nacisnij Ctrl+C w dowolnym momencie, aby bezpiecznie przerwac i zapisac plik.")

    fout = open(out_path, "wb")
    fids = open(ids_path, "w")

    try:
        while total_bits < target_bits:
            req_id = random.randint(1, 0x7FFFFFFF)
            pkt = build_request(KEY_LEN_BYTES, req_id, dev_id)
            try:
                sock.sendto(pkt, (HOST, PORT))
                resp, _ = sock.recvfrom(128)
                timeout_count = 0
            except socket.timeout:
                timeout_count += 1
                if timeout_count == 1 or timeout_count % 10 == 0:
                    log("Brak odpowiedzi na UDP %s:%d (czy QKDSequence juz dziala?). Czekam..." % (HOST, PORT))
                time.sleep(2.0)
                continue

            status, err, key_bytes, khw, klw = parse_response(
                resp, KEY_LEN_BYTES, req_id, dev_id
            )

            if status == "OK":
                fout.write(key_bytes)
                fids.write("%08x %08x\n" % (khw, klw))
                chunks += 1
                total_bits += len(key_bytes) * 8
                waiting_notified = False
                if chunks % 100 == 0 or total_bits >= target_bits:
                    fout.flush()
                    fids.flush()
                    log("Zapisano: %d bitow (%d bajtow, %d paczek)" % (
                        total_bits, total_bits // 8, chunks
                    ))
            elif status == "ERR" and err == 1:
                fout.flush()
                fids.flush()
                if not waiting_notified:
                    log("Bufor RAM pusty (%d bitow juz bezpiecznie na dysku). Czekam na kolejna destylacje..." % total_bits)
                    waiting_notified = True
                time.sleep(EMPTY_WAIT)
            elif status == "ERR" and err == 4 and dev_id == 1:
                log("Blad 4 dla device_id=1 -> przelaczam na device_id=0")
                dev_id = 0
            else:
                log("Ostrzezenie: status=%s err=%s (%s) - ponawiam za 1 s" % (
                    status, err, ERR_MSGS.get(err, "nieznany")
                ))
                time.sleep(1.0)
    except KeyboardInterrupt:
        log("\nPrzerwano przez uzytkownika (Ctrl+C).")
    finally:
        fout.flush()
        fids.flush()
        fout.close()
        fids.close()
        sock.close()
        log("ZAKONCZONO. Zapisano lacznie: %d bitow (%d bajtow) w %s" % (
            total_bits, total_bits // 8, out_path
        ))

if __name__ == "__main__":
    main()