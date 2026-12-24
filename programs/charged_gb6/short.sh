#!/bin/bash
# short.sh : some controls and one share, a few minutes. Not a proof of Theorem 12 (c); for that see README.md. Last line RESULT ALL CHECKS PASSED, or exit code 1.
F=0; no(){ echo "NOT AS IT SHOULD BE: $1"; F=1; }
g++ -O3 -std=c++17 -w -ffp-contract=off -o charged_gb6 charged_gb6.cpp || no "compiling"
./charged_gb6 round || no "outward rounding"
python3 check_formula.py 2 4 || no "formula against Theorem 11"
python3 far_bound.py || no "region x<=3/10"
END=$(( $(date +%s) + 600 ))
if ./charged_gb6 part control_neutral 0 100000 $END; then no "control_neutral was closed"; fi
if ./charged_gb6 part control_corner 0 100000 $END; then no "control_corner was closed"; fi
if ./charged_gb6 part a1_nearr2 0 10 $END; then no "a mistyped share was accepted"; fi
for s in $(./charged_gb6 names); do for ((k=0;k<$(./charged_gb6 parts "$s");k++)); do ./charged_gb6 box "$s" $k; done; done > boxes.txt
python3 cover.py BOX boxes.txt || no "the grid does not cover"
sed 1234d boxes.txt > less.txt; if python3 cover.py BOX less.txt; then no "a missing part was not noticed"; fi
./run_share.sh a2_mid 0 1 600 > share.txt || no "share a2_mid"
sed 's/^RESULT/share:/' share.txt
if [ $F -eq 0 ]; then echo "RESULT ALL CHECKS PASSED"; else echo "FAILED"; exit 1; fi
