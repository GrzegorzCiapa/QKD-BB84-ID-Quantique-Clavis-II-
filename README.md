# QKD BB84 (ID Quantique Clavis II) – Key Validation & Statistical Analysis

[Polski](#polski) | [English](#english)

---

<a name="polski"></a>
## Polski

Katalog zawiera fizyczny materiał kluczowy pozyskany w eksperymencie optycznej dystrybucji klucza (protokół BB84, szpula światłowodowa 6,632 km) na systemie **ID Quantique Clavis II** oraz skrypt i artefakty wynikowe jego analizy statystycznej (NIST SP 800-22).

### Skrypty

- **`qkd_stage2.py`** – główny skrypt walidacyjny w języku Python. Wczytuje binarny ciąg klucza, weryfikuje unikalność identyfikatorów paczek `KeyID` oraz telemetrię sesji z `rawlogs`, oblicza entropię Shannona, min-entropię i korelacje (ACF/CCF), porównuje dodatkowe metody post-processingu (von Neumann, XOR-folding 2:1, SHA-256), uruchamia baterię 12 testów **NIST SP 800-22** (test pojedynczy 1M bitów + analiza wielosekwencyjna K = 100) i generuje wszystkie wykresy, tabele oraz ziarno PQC.

### Dane wejściowe (akwizycja na Clavis II)

- **`klucz_qkd_1M.bin`** – binarny plik z fizycznym kluczem QKD (1 050 112 bitów = 131 264 bajty; 4 102 paczki po 256 bitów), pobrany z pamięci RAM usługi *Key Manager* po wbudowanym wzmocnieniu prywatności (*Privacy Amplification* macierzą Toeplitza).
- **`klucz_qkd_1M_ids.txt`** – rejestr 4 102 unikalnych, 64-bitowych identyfikatorów `KeyID` pobranych paczek z 8 kolejnych cykli destylacji (kontrola braku duplikatów).
- **`rawlogs_20261204_klucz`** – pełny log telemetrii sesji `QKDSequence` z urządzenia Clavis II (parametry kalibracji, widzialność interferometru, QBER, SKR, statystyki przesiewania i PA).

### Wygenerowane materiały kryptograficzne

- **`qkd_seed_pqc.hex`** – wyeksportowane 512-bitowe ziarno entropii (64 bajty w zapisie szesnastkowym) pobrane bezpośrednio z `klucz_qkd_1M.bin`, gotowe do zasilenia algorytmów postkwantowych (np. ML-KEM).
- **`qkd_sha256_key.bin`** – wariant klucza (525 056 bitów = 65 632 bajty) po dodatkowym kondycjonowaniu funkcją SHA-256 (512 → 256 bitów), wygenerowany do celów porównawczych z generatorem EQRNG.

### Raporty i tabele wynikowe

- **`qkd_stage2_report.json`** – zbiorczy raport JSON ze wszystkimi wynikami analizy (integralność, podsumowanie `rawlogs`, entropia dla m ∈ {1, 2, 3, 4, 8}, korelacje, p-wartości NIST, sumy kontrolne SHA-256).
- **`qkd_stage2_results.csv`** – pełne zestawienie wyników testów NIST SP 800-22 (α = 0,01) dla przebiegów pojedynczych oraz analizy wielosekwencyjnej (K = 100).
- **`qkd_stage2_table.tex`** – gotowa tabela w formacie LaTeX (pakiet `booktabs`) z wartościami p testów pojedynczych NIST SP 800-22.

### Wykresy (300 DPI)

- **`qkd_stage2_patterns.png`** – rozkład częstości wzorców 1-, 2- i 3-bitowych dla surowego klucza QKD (po PA) oraz wariantów po dodatkowym przetwarzaniu.
- **`qkd_stage2_autocorr.png`** – funkcja autokorelacji całego ciągu (lag 1–50) oraz korelacja wzajemna pierwszej i drugiej połowy klucza (lag -50..50) z pasmem ufności 95%.
- **`qkd_stage2_nist_pvalues.png`** – wykres wartości p testów pojedynczych NIST SP 800-22 w skali logarytmicznej z zaznaczonym progiem istotności α = 0,01.

### Uruchomienie

Wymagane biblioteki Python 3: `numpy`, `scipy`, `matplotlib`.

```bash
python qkd_stage2.py
```

Opcjonalnie ze wskazaniem własnych ścieżek lub w trybie testowym:

```bash
python qkd_stage2.py --key klucz_qkd_1M.bin --ids klucz_qkd_1M_ids.txt --rawlogs rawlogs_20261204_klucz
python qkd_stage2.py --demo
```

---

<a name="english"></a>
## English

This repository contains the physical secret key material acquired during an optical Quantum Key Distribution experiment (BB84 protocol, 6.632 km single-mode fiber spool) on an **ID Quantique Clavis II** system, along with the validation script and statistical analysis artifacts (NIST SP 800-22).

### Scripts

- **`qkd_stage2.py`** – main Python validation pipeline. Loads the binary QKD key, verifies `KeyID` packet uniqueness and `rawlogs` session telemetry, computes Shannon entropy, min-entropy, and correlations (ACF/CCF), compares additional post-processing methods (von Neumann, 2:1 XOR-folding, SHA-256), runs a 12-test **NIST SP 800-22** suite (1 Mbit single sequence + K = 100 multi-sequence analysis), and exports all plots, tables, and the PQC seed.

### Input Data (Acquired from Clavis II)

- **`klucz_qkd_1M.bin`** – raw binary file containing the physical QKD secret key (1,050,112 bits = 131,264 bytes; 4,102 packets of 256 bits), dumped from the *Key Manager* RAM buffer after built-in Toeplitz-matrix Privacy Amplification.
- **`klucz_qkd_1M_ids.txt`** – log of 4,102 unique 64-bit `KeyID` packet identifiers across 8 consecutive distillation cycles (used to verify zero duplicates).
- **`rawlogs_20261204_klucz`** – full `QKDSequence` telemetry log from Clavis II (calibration parameters, interferometer visibility, QBER, SKR, sifting and PA statistics).

### Generated Cryptographic Materials

- **`qkd_seed_pqc.hex`** – exported 512-bit entropy seed (64 bytes in hexadecimal format) taken directly from `klucz_qkd_1M.bin`, ready to seed post-quantum algorithms (e.g., ML-KEM).
- **`qkd_sha256_key.bin`** – conditioned key variant (525,056 bits = 65,632 bytes) after additional SHA-256 hashing (512 → 256 bits), generated for comparative benchmarking against an EQRNG source.

### Reports & Output Tables

- **`qkd_stage2_report.json`** – comprehensive JSON report containing all validation outputs (integrity checks, `rawlogs` summary, entropy for m ∈ {1, 2, 3, 4, 8}, correlations, NIST p-values, SHA-256 checksums).
- **`qkd_stage2_results.csv`** – full CSV summary of NIST SP 800-22 test results (α = 0.01) for both single-sequence and multi-sequence (K = 100) runs.
- **`qkd_stage2_table.tex`** – publication-ready LaTeX table (`booktabs` format) listing single-sequence NIST SP 800-22 p-values.

### Plots (300 DPI)

- **`qkd_stage2_patterns.png`** – frequency distribution of 1-, 2-, and 3-bit patterns for the raw QKD key (post-PA) and additionally processed variants.
- **`qkd_stage2_autocorr.png`** – autocorrelation function of the full key (lag 1–50) and cross-correlation between the first and second halves of the sequence (lag -50..50) with 95% confidence bounds.
- **`qkd_stage2_nist_pvalues.png`** – log-scale scatter plot of single-sequence NIST SP 800-22 p-values with the α = 0.01 significance threshold.

### Usage

Required Python 3 packages: `numpy`, `scipy`, `matplotlib`.

```bash
python qkd_stage2.py
```

Optional custom file paths or synthetic demo mode:

```bash
python qkd_stage2.py --key klucz_qkd_1M.bin --ids klucz_qkd_1M_ids.txt --rawlogs rawlogs_20261204_klucz
python qkd_stage2.py --demo
```
