# Hägele’s (3,3) refined BMV lower bound in all dimensions

Build `note.tex` with Tectonic 0.17.0 (`tectonic note.tex`), or run
`pdflatex note.tex` twice. The bibliography is in `note.tex`.

`python3 check.py` checks the two cubic coefficient identities on
`{0,…,8}^3`, the defect identity, pinching bound and equality criteria on
24 real positive semidefinite matrix pairs in sizes 1–6, and the
two-eigenvalue trace-power and pinching bounds on 36 cases in sizes 3–5.
All checks use exact integer or rational
arithmetic. The note gives proofs for arbitrary finite complex matrices.

`RefinedBMV.E33_all` proves the positive semidefinite trace-power bound
and `RefinedBMV.L33_all` proves the Hermitian exponential lower bound.
The note links both declarations and their dimension-four specializations
at a fixed revision. The four corollaries have written proofs in the note.

The note is licensed under CC BY 4.0.
