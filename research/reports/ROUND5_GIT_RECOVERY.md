# Round 5 Git Recovery & Integration Report

- **Branch:** `arena/60f56d65-idempotent-decomposition`
- **Original local HEAD (Round 5):** `c2df797392cfee33c546fd77a1748786a42e7abd`
- **Original remote HEAD (Rounds 1–4):** `1e99a713b17dfb2b3358db925136657158414d59`
- **Common merge base:** `8571907b2eda10cde0a5c6a715bb6794ff77b978` (`main`)

## Backup Artifacts (Outside Repository Working Tree)
- `/tmp/round5_backup/round5_c2df797.bundle` — SHA-256: `26da7c856f13399f937696a6b443463fcec7633901abc8bd9a0832cc3eb95115` (`git bundle verify`: okay)
- `/tmp/round5_backup/research_backup_c2df797.zip` — SHA-256: `35d99878c2eb93c91d2cd28339b46b47fd19e7a43c7481326519f2bac9da9b0a`

## Divergence & Conflict Resolution
All Rounds 1–4 source, test, data, manuscript, and report files were byte-for-byte identical between `c2df797` and `1e99a71`. The only merge conflicts were 6 binary Python bytecode caches in `research/src/__pycache__/*.pyc`, resolved by keeping the current compiled local bytecode (`--ours`). No source, test, data, report, manuscript, or original ZIP file conflicted.

## Verification
- **25 / 25** regression tests passing (`test_all_wp.py`, `test_round2.py`, `test_round3.py`, `test_round4.py`, `test_round5_f13.py`).
- All 5 original repository `.zip` files confirmed byte-for-byte identical by SHA-256 inside `test_original_zip_files_preserved`.
- Both `1e99a71` and `c2df797` preserved as ancestors of the final merge commit.
- `main` untouched; no force-push used.
