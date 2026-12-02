# From Dirac gauge theories to mesons and baryons

The teaching edition uses DIN A4 paper. All five figures are available as vector PDFs for typesetting and PNGs for Markdown.

## Typesetting

With XeLaTeX, the Latin Modern fonts and standard TeX Live packages installed, build the supplied complete LaTeX source from this directory.

    xelatex paper-a4.tex
    xelatex paper-a4.tex

## Editing

Edit the text and worked problems in **paper.md**. Run **python build_tex.py** with Pandoc 3 available to regenerate the complete LaTeX source. **layout.tex.in** controls the A4 page design and typography.

To recompute the plots, run **python make_figures.py** with NumPy, SciPy and Matplotlib installed. This writes both vector PDFs and PNGs into **figures/**. The existing plots are sufficient to typeset the paper without Python or Pandoc.
