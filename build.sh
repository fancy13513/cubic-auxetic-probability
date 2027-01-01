set -eu
export OPENBLAS_NUM_THREADS=1
python verify.py > exact.txt
pandoc cubic.md -s -o cubic.tex -V geometry:margin=23mm -V fontsize=11pt -V mainfont='Latin Modern Roman' -V CJKmainfont='Noto Serif CJK SC' --pdf-engine=xelatex
tectonic cubic.tex
