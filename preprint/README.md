# When does a first-exon junction identify a changing promoter in the developing mouse brain?

Robin Gounder and Samuel Schmidt

The manuscript is article.pdf. Compile article.tex with LuaLaTeX three times from this directory.

The sensitivity folder contains the additional analysis, input tables, provenance, source figure and results. Run python sensitivity/reproduce.py with Python, NumPy, pandas, SciPy and Matplotlib. The PDF uses Arial. The tables start from the original study outputs. This script reproduces the added analysis and graphic only. Existing study materials are in the [project repository](https://github.com/Kohze/dtu-paired-promoters-and-chromatin).

## Further analysis

The cell-level comparison and conditional Evl analysis are in extension. Use extension/cell_plot.py for the added figure after the steps in extension/README.md. The sensitivity folder reproduces the depth sweep.

## Additional evidence

The fetal splice paths, paired-read controls, coding sequences and Figure 5 are documented in [research/README.md](research/README.md). Run python -B reproduce.py from that directory in a working copy.
