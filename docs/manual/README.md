# Building the AutoSym manual

[Read the PDF](autosym-manual.pdf) · [Documentation](../README.md) ·
[Studies](../../Examples/README.md)

The checked-in Markdown is the source for the tutorials, theory,
algorithms, applications, workflows and reference. The study inputs
and outputs between `<!-- calculation -->` and `<!-- end calculation -->`
come from the corresponding `.wl` file. Edit the script, including its
independent checks, before refreshing those sections. Prose outside them
is hand-written. `chapters/` contains the book-specific front matter and
appendices; `figures/` contains the original TikZ and PGFPlots drawings.
`references.bib` maps paper links to print citations.

## Reproduce the calculations

Run commands from the **repository root**. Use Python 3.9 or later
(standard library), Pandoc 3.14 and `math` on `PATH` or set `MATH` to the
kernel executable. The calculations use Wolfram Language 14.0 with
SNEG 2.2.2 available to a fresh `-noinit` kernel. No notebooks, solver
data files or network requests are required to rebuild the examples.

```sh
python3 docs/check.py
```

This runs each study in a separate process, compares the full excerpt
and `InputForm` results with its README, evaluates the tutorial sessions
in page order, and checks Markdown math delimiters, links to repository
files and coverage of the public interface. The core suite is separate:

```sh
math -noinit -noprompt -script Tests/Run.wl
```

To re-evaluate and **replace** study excerpts and results after editing
the canonical calculation, run:

```sh
python3 docs/check.py --only studies --update
```

Inspect the resulting changes, including the interpretation and any
figures. `--only sessions` checks just the annotated tutorial blocks;
`--only markdown` requires only Python and Pandoc. `--solver` additionally
executes the NRG guide's two solver runs and removes their temporary
directories on success. Use a version-9 `nrg` on `PATH` or set
`NRG_EXECUTABLE` to its absolute path. The independent all-type test is
described in the [root README](../../README.md#regression-models).

## Typeset an edition

The build reads the saved results; it can run on a host without a
Wolfram kernel. Use Python, Pandoc 3.14 and a full TeX Live installation
with LuaLaTeX, KOMA-Script, `latexmk`, Biber, MakeIndex, TikZ, PGFPlots,
TeX Gyre Pagella and its math font, Fira Sans and Fira Mono.

```sh
python3 docs/manual/build.py
python3 docs/check.py --only markdown
qpdf --check docs/manual/autosym-manual.pdf
```

`build.py` converts the Markdown to temporary LaTeX in `generated/`,
applies the print table widths and bibliography mappings, and invokes
`latexmk` on [autosym-manual.tex](autosym-manual.tex). Rebuild the PDF
after changing any included page, script output, figure or reference.
Check the log for missing glyphs, unresolved references and overfull
boxes, then inspect the pages containing equations, tables, code and
plots. Only the finished PDF belongs with the sources; the intermediate
files are ignored.
