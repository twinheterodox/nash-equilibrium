Bounds on Nash equilibria in five-player binary games
2 December 2026

The maximum number of Nash equilibria in a generic five-player game with
two actions per player lies between 191 and 275. The integer example certifies
at least 191 distinct regular equilibria. The upper bound holds for every
generic game. The paper also gives bounds for more players. It proves that
one game can attain the maximum in the interior and the maximum with all
remaining players mixing on each of three facets. The paper is written for
readers familiar with mixed strategies, Jacobians and the contraction
mapping theorem. It introduces the index convention and cube geometry.

Read the paper

  output/pdf/five-player-nash-bounds.pdf   Reader PDF
  output/supplements/five-player-nash-certificate-v1.zip   Version 1 certificate
  paper/five-player-nash-bounds.tex       Editable LaTeX manuscript
  paper/build-record.json                 Compiler and page count
  checks/README.txt                       Verification commands and expected counts
  sources/references.txt                  Prior results and source versions
  review/verification.txt                 Scope of the mathematical and reader reviews

Rebuild from the project root with Python 3, pdfLaTeX (including embedfile)
and Poppler's pdfinfo.

  python3 tools/build_paper.py

The build packages the inputs, five verification programs and their guide
from checks/ into a reproducible ZIP. The link at the start of Section 2.2
opens the copy embedded in the PDF. To save this copy from the command line,
run the following in the directory containing the reader PDF.

  pdfdetach -savefile five-player-nash-certificate-v1.zip five-player-nash-bounds.pdf

Extract the ZIP and follow checks/README.txt. The same commands work in
the source project. All five verification programs use only the Python
standard library.

To reproduce the final audit's exact totals for the two comparison games,
run the independent checker from the project root.

  python3 -B review/check_comparison_totals.py checks

Its argument can also be the checks/ directory extracted from the PDF.
The checker tests every candidate for singularity and fixed-player
indifference. It finds exactly 189 equilibria (145 boundary, 44 interior)
and 181 equilibria (154 boundary, 27 interior), respectively, for
payoffs-189.json and payoffs-boundary.json.
