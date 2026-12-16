# D(9): the minimum ratio of largest to smallest distance among 9 points in the plane

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24749327.svg)](https://doi.org/10.5281/zenodo.24749327)

Author: Novain Shibu (ORCID 0009-0001-5143-6088)
Cite: Novain Shibu, *D(9): a computer-assisted proof of the minimum max-to-min distance ratio for 9 points in the
plane*, Zenodo, 2026. https://doi.org/10.5281/zenodo.24749328 (v1.0.0)

Claim (computer-assisted): D(9) = 2.569236979951405834635090054637118325395313203171594484454041303717...
attained by the 9-point configuration found by E. Daroczy-Kiss (2005, D(9) < 2.5693) and listed on Erich Friedman's page
as found by David Cantrell (2009); D(9)^2 = 6.6009786591498205...
The optimal configuration is unique up to similarity. Known before: n <= 7 (Bateman-Erdos 1951),
n = 8 (Bezdek-Fodor 1999). For n = 9, Audet, Fournier, Hansen and Messine (2010) conjectured that this configuration is
optimal. Hanchu Huang published an independent computer-assisted proof in December 2026
(https://hexagonmath.org/2612.00404v1).

History reference: E. Daroczy-Kiss, *A new bound for the minimal diameter of nine coplanar congruent disks*, Annales Univ.
Sci. Budapest., Sect. Comp. 25 (2005), 25-35.

Read PROOF.md first. Every step is either proved on paper there or checked by a program with rigorous arithmetic.

## Reproduce (Python 3.12, numpy, scipy, mpmath; a 6-core laptop)
| step | command | time | result file |
|---|---|---|---|
| 1. exact optimum (Krawczyk) | `python krawczyk_n9.py` | ~1 min | certificates/krawczyk_n9.json |
| 2. safe balls for all 20 copies | `python cert_images_n9.py` | ~1 min | certificates/images_n9.json |
| 2b. independent re-check of the balls | `python recheck_certs_n9.py` | ~1 min | certificates/n9_cert_recheck_2026-12-02.txt |
| 3. global search, program 1 | `python verify_d9.py 6 8` | ~6-8 min | certificates/n9_rigorous_search_v3_2026-12-02.txt |
| 3b. global search, program 2 (independent) | `python verify2_d9.py 6` | ~5 min | certificates/n9_program2_search_2026-12-02.txt |
| 4. self-tests (trace, conventions, rounding) | `python review_d9.py`, `python review2_d9.py` | ~4 + 8 min | certificates/n9_self_review_2026-12-01.txt |

Status: not yet peer reviewed. Corrections and independent re-implementations are very welcome.

## How this was made
The code was written with the help of an AI coding assistant. Every result above is produced by the scripts in this
repository and can be re-run with `sh reproduce.sh` (~25 min on a 6-core laptop).

## License
Code (*.py, reproduce.sh): MIT License (LICENSE). Text and certificates (PROOF.md, README.md, certificates/, *.npy):
CC BY 4.0 (LICENSE-text).
