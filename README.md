# Spin-2 gravitational Teukolsky mode stability for fourteen branches and linearized strong cosmic censorship on Kerr-de Sitter black holes

Version 1.0.1, 2026-12-25.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25620868.svg)](https://doi.org/10.5281/zenodo.25620868)

Author: Michaël Perreault (ORCID 0009-0003-0017-7658).

## Contents

- `paper.md` and `kerr-ds-spin2-scc.pdf`: the research paper.
- `intro/intro.md` and `intro/intro.pdf`: an introductory text with almost no equations.
- `figures/`: the figures of the research paper.
- `code/`: the three C99 directed-rounding interval programs (`kds_spin2_cert.c`, `kds_spin2_scc_cert.c`, `kds_spin2_scc_2d.c`), the join checker (`link_check.py`), symbolic and high-precision verifiers (`verify_spin2_reconstruction.py`, `verify_mpmath.py`), replay scripts, and figure scripts.
- `results/`: archived outputs for all 47 `-O0 == -O2` paired jobs, join checks, symbolic/mpmath checks, binary audit, and `SHA256SUMS`.
- `PROVENANCE.md`: timeline, authorship, and use of AI.

## Verification

```bash
cd code
bash replay_spot.sh box_m1_l2 out_spot1     # fast spot check (~3s)
bash replay_spot.sh s03 out_spot2           # segment s03 spot check (~15s)
bash replay01_p2.sh out_ms_p2 4             # all 16 mode-stability jobs at -O0 and -O2
bash replay02_scc_p2.sh out_scc_p2 8        # all 20 spin segments + 6 sabotages + 19 joins
bash replay03_2d.sh out_scc_2d 2            # both 2D open rectangles + 3 sabotages
python3 -B link_check.py ../results/scc_p2
python3 -B verify_spin2_reconstruction.py   # needs sympy, mpmath
python3 -B verify_mpmath.py                 # needs mpmath
cd ../results && sha256sum -c SHA256SUMS
```

The C99 programs require GCC on x86-64 with IEEE-754 SSE2 rounding control (`-std=c99 -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -fno-builtin`, zero `libm`).

## Licenses

The manuscripts and figures are licensed under CC BY 4.0 (`LICENSE-paper.md`). The code is licensed under the MIT license (`LICENSE`).
