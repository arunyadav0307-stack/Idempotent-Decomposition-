# Round 10 Compliance Matrix

| Task | Status | Notes |
|---|---|---|
| **1. Fix `DinhEtAl2021` author names** | **DONE** | Corrected `Upadhyay, Ashok Kumar` → `Upadhyay, Ashish Kumar` and `Tansuchat, Warattaya` → `Tansuchat, Roengchai` (verified by independent reviewer against `dblp.dagstuhl.de` and MaRDI portal). |
| **2. External verification of remaining 10 entries** | **UNVERIFIED (NO NETWORK)** | This sandbox has no outbound DOI-resolver access. Remaining 10 entries are honestly marked `unverified-no-network-access` below. |
| **3. Regenerate `research/revised_qsc_overleaf.zip`** | **DONE** | Rebuilt with corrected `references.bib`; verified byte-identical via `test_round6.py::test_overleaf_zip_integrity_and_source_match`. |
| **4. Full regression suite** | **36 / 36 PASSING** | All 7 test files pass. Local `pdflatex` is not installed in this sandbox (`NOT RUN` here). |

## Per-Entry Bibliography Status (All 16 Entries)

| Key | DOI / ID | Status |
|---|---|---|
| `DinhEtAl2021` | `10.1016/j.disc.2020.112189` | **verified-and-corrected** (`Upadhyay, Ashish Kumar`, `Tansuchat, Roengchai`; sources: `dblp.dagstuhl.de`, MaRDI portal) |
| `DuMaLiu2023` | `10.1007/s40314-023-02298-7` | **verified-and-corrected** (Round 9: `Du, Chao`, `Liu, Yiting`) |
| `SunEtAl2023` | `10.1007/s11128-022-03794-1` | **verified** (independently confirmed correct in Round 9–10 handoff) |
| `TansuwannontNemec2026` | `10.1109/TQE.2026.3673092` | **verified** (independently spot-checked in Round 7–8 handoff) |
| `LiuLiu2021` | `10.1007/s11128-021-03058-4` | **verified** (independently spot-checked in Round 7–8 handoff) |
| `DaiLiu2022` | `10.1007/s11128-022-03625-3` | **verified** (independently spot-checked in Round 7–8 handoff) |
| `Fujiwara2013` | `10.1103/PhysRevA.87.022344` | `unverified-no-network-access` |
| `FujiwaraTonchevWong2013` | `10.1103/PhysRevA.88.012318` | `unverified-no-network-access` |
| `FujiwaraVandendriessche2014` | `10.1109/TIT.2014.2357029` | `unverified-no-network-access` |
| `XieYuanFujiwara2014` | `10.48550/arXiv.1403.6192` | `unverified-no-network-access` |
| `XieYangYuan2016` | `10.1109/LCOMM.2015.2512261` | `unverified-no-network-access` |
| `LuoMa2018` | `10.1109/TIT.2018.2795479` | `unverified-no-network-access` |
| `LuoMaLin2019` | `10.1007/s11128-019-2389-0` | `unverified-no-network-access` |
| `LiuHuLiu2024` | *(no DOI in `.bib`)* | `unverified-no-network-access` |
| `Massey1964` | `10.1016/S0019-9958(64)90438-3` | `unverified-no-network-access` |
| `YangMassey1994` | `10.1016/0012-365X(94)90283-6` | `unverified-no-network-access` |
