#!/bin/sh
# Re-run the whole D(9) proof from scratch (Python 3.12 + numpy + scipy + mpmath; ~25 min on a 6-core laptop).
# Each step overwrites its certificate/log file; compare with the shipped copies.
set -e
python krawczyk_n9.py                                                  # Step 1: exact optimum (Krawczyk)
python cert_images_n9.py                                               # Step 4: safe balls for all 20 copies
python recheck_certs_n9.py  | tee certificates/n9_cert_recheck.txt     # independent re-check of Step 4
python verify_d9.py 6 8     | tee certificates/n9_program1.txt         # Step 5-6, program 1
python verify2_d9.py 6      | tee certificates/n9_program2.txt         # Step 5-6, program 2 (independent)
python review_d9.py         | tee certificates/n9_review1.txt          # self-tests, program 1
python review2_d9.py        | tee certificates/n9_review2.txt          # self-tests, program 2
echo "Every step above must end in PASS / CLOSED / NO BUGS."
