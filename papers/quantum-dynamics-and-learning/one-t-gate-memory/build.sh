#!/bin/sh
# Builds paper.pdf: the Letter (paper.tex) followed by the Supplemental Material (supplement.tex).
# Needs a TeX distribution with REVTeX 4.2, Ghostscript (gs) and pdfinfo (poppler). Run from this directory: sh build.sh
set -e
mkdir -p build
latex() { # job name, TeX code
  for i in 1 2 3; do
    pdflatex -interaction=nonstopmode -output-directory=build -jobname="$1" "$2" >/dev/null || true
    [ $i = 1 ] && { (cd build && BIBINPUTS=..: bibtex "$1" >/dev/null) || true; }
  done
  grep -E "^!|undefined|Overfull|multiply defined" "build/$1.log" && { echo "check build/$1.log"; exit 1; }
  grep "Output written" "build/$1.log"
}
latex letter '\input{paper}'
N=$(pdfinfo build/letter.pdf | awk '/^Pages/{print $2}')
latex supplement "\\AddToHook{cmd/maketitle/after}{\\setcounter{page}{$((N+1))}}\\input{supplement}"
printf '[/Title (One T gate per step makes a quantum memory exponentially costly to replace) /Author (Markus Baumann) /DOCINFO pdfmark\n' > build/info.txt
gs -q -dNOPAUSE -dBATCH -sDEVICE=pdfwrite -dCompatibilityLevel=1.7 -dPrinted=false -dAutoRotatePages=/None \
   -sOutputFile=paper.pdf build/letter.pdf build/supplement.pdf build/info.txt
pdfinfo paper.pdf | grep -E "Title|Pages"
