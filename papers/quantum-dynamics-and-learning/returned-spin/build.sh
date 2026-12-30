#!/bin/sh
# Builds paper.pdf: the Letter (paper.tex) followed by the Supplemental Material (supplement.tex).
# Needs a TeX distribution with REVTeX 4.2 and Python 3 with pypdf. Run from this directory: sh build.sh
set -e
mkdir -p build
latex() { # job name, TeX file
  for i in 1 2 3; do pdflatex -interaction=nonstopmode -output-directory=build -jobname="$1" "$2" >/dev/null || true; done
  grep -E "^!|undefined|Overfull|multiply defined" "build/$1.log" && { echo "check build/$1.log"; exit 1; }
  grep "Output written" "build/$1.log"
}
latex letter paper.tex
latex supplement supplement.tex
"${PYTHON:-python3}" combine.py
