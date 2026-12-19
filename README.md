# Locked planar dumbbells with unequal tips

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposers (50% each), including equal supervision and computational resources. 19 December 2026 UTC.

[Eight-page proof for review](proof.pdf) · [source](proof.md) · [background and checks](log.md) · [selected UTC tool events](trace.jsonl)

How balanced can the ends of each body be while allowing a noncollinear energy minimum of two disjoint planar Newtonian dumbbells? The target is a certified interval of width at most 0.0001 for the supremum of the smallest tip fraction, measured within each body. The current proposed bounds are 0.01013 and 0.25. These results concern positive definite reduced Hessians at fixed angular momentum. Stable linear oscillations alone do not suffice.

![Exact geometry, with a second view enlarged vertically](orbit.png)

## Reproduction

Tested in CPython 3.12.3. With python-flint 0.9.0, run:

```sh
python -B verify.py
```

[Reference output](check_output.txt). No downloads or input files are needed. The exact formulas on page 3 prove stationarity. Arb checks the strict inequalities at 192 bits. Four perturbations are expected to be rejected. The default geometry is the exact decimal tuple in equation (4); the printed fractions are only enclosures. The checker is for a lower-bound witness with both rods on positive rays. It does not cover the full optimization domain. The upper bound is analytic (pages 4–6).

Independent diagnostics:

- With mpmath 1.3.0, `python -B audit.py` solves the transverse-force equations and differentiates the physical energy in a Cartesian gauge at 90 decimal digits. [Output](audit_output.txt).
- With SymPy 1.14.0, `python -B stress.py` checks component identities and samples rational geometries. [Output](stress_output.txt). Neither samples nor floating-point residuals establish a universal upper bound.
- With NumPy 2.5.5 and Matplotlib 3.11.2 plus python-flint, `python -B figure.py` makes the figure. Rebuild the PDF with Pandoc, pdfLaTeX and [the style file](layout.tex):

```sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily=newtxtext
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted with the research, software, derivations and writing. Original text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); original code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Source excerpts in the trace are attributed in the research log.
