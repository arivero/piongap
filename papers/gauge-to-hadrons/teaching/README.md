# From Dirac gauge theories to mesons and baryons

The teaching edition uses A4 paper. All five figures are available as vector PDFs for typesetting and PNGs for Markdown.

## Reading and typesetting

[Current Markdown](paper.md) · [Current A4 PDF](paper-a4.pdf) · [Editable bundle](paper-a4-source.zip)

From the repository root, run `make papers/gauge-to-hadrons/teaching/paper-a4.pdf`. The source is `paper.md`. The build uses Pandoc 3, Python 3, XeLaTeX, Latin Modern and standard TeX Live packages. The standalone `paper-a4.tex` in the repository is the earlier 2 December edition retained for students.

In the extracted bundle, generate and typeset the revised edition as follows.

~~~sh
python3 build_tex.py revised.tex
xelatex revised.tex
xelatex revised.tex
~~~

Edit `layout.tex.in` to change the page design. The supplied plots suffice. To recompute them, run `python3 make_figures.py` with NumPy, SciPy and Matplotlib installed. This writes both vector PDFs and PNGs into `figures/`.
