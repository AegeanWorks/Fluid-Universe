# paper/

Two separate documents:

| File | Status |
|---|---|
| `koide_z3_rg.tex` | Paper A. Z3 circulant algebra, pole-mass fit, one-loop running. Every number regenerates from `python -m phenomenology.run_all`. |
| `fluid_universe_speculation.tex` | Paper B. Speculative nematic-fluid UV picture. Contains no results. Must not be merged into Paper A. |

Both are plain LaTeX with no generated figures yet; compile with `pdflatex` if a TeX installation is available. The repository does not require TeX to run the tests.

## Publication workflow

Manuscripts intended for submission are **not** written here: they live in the
sibling `projects/article-writer` workspace (`python article_writer.py new --slug
<slug> ...`), one article repository per manuscript, with its own citation and
verification gates. This folder keeps internal notes, derivation drafts and the
`paper/`-level proof assessments only; cross-link the article slug from the
relevant claim row when a manuscript exists. See ADR-194.

## Notes

- [`d3_prediction_audit.md`](d3_prediction_audit.md): look-elsewhere test of the d=3
  closed-form predictions against a 144,711-formula null (all seven matches are
  ordinary; the exact algebraic results are outside its scope).
- [`unification_status.md`](unification_status.md): evidence map of the unification
  programme (exact algebra, numerical lead, falsified dynamics, open derivations).
- [`d3_joint_null_audit.md`](d3_joint_null_audit.md): calibration of the d=3
  joint-uniqueness count; the recorded look-elsewhere p < 0.005 is withdrawn and
  the surviving evidence is the six-value agreement (chi^2 = 6.23 for 6 dof).
