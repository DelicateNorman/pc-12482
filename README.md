# PC-12482 · A Lorentz billiard without periodic triangles of either sign

[Proof](submission/proof.pdf) · [Source](submission/proof.md) · [Independent checks and log](log.md) · [Check output](check_output.txt)

An explicit one-parameter analytic family of strictly convex ovals has no nonsingular spacelike or timelike three-periodic trajectories for sufficiently small nonzero perturbations. These are the two non-null signs in the question. The argument treats all triangles by reducing the three reflection conditions to one boundary derivative and resolving both singular ends. Higher periods remain open here.

## Checks

Use assertions. The reference environment used Python 3.12.3, SymPy 1.14.0 and mpmath 1.3.0.

~~~sh
python3 -I submission/check.py
python3 -I submission/replay.py
~~~

The first program checks symbolic identities. The second solves the two turning reflection equations at high precision and evaluates the third. Neither is required for the proof. The small parameter threshold in the theorem is existential.

To regenerate the PDF use Pandoc and pdfLaTeX.

~~~sh
cd submission
pandoc proof.md -s --number-sections -V geometry:margin=0.8in -V fontsize=11pt -V fontfamily=amsfonts -V colorlinks=true -o proof.tex
pdflatex -halt-on-error proof.tex
pdflatex -halt-on-error proof.tex
~~~

[Selected timestamped operations](trace/actions.jsonl) document the development and verification steps. This is a partial action log.
