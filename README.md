# How high do shape instabilities reach on a freely pulsating bubble?

[23-page analysis](proof.pdf) · [source](proof.md) · [figure](edge.pdf) · [audit notes](log.md)

**Updated question, 29 December.** See [the new point-process question and first moment theorem](edge-law.pdf) and [source](edge-law.md). This supersedes (2) of the original analysis, which remains here for the model, proofs and background. The new question asks about the joint distribution of counts at the sparse edge, including the last mode.

[Addendum checks](edge_audit.py): with SymPy 1.14.0 and mpmath 1.3.0 run `python edge_audit.py`. The script checks the coefficient and transformation, rejects a sign error, compares against the radial ODE at 55 decimal digits and tests the void example. Numerical checks do not prove the proposed joint law. To build the addendum, substitute edge-law.md and edge-law.pdf for the two proof filenames below and change 28 to 29 in the header date. [Ten additional tool excerpts](edge-records.jsonl).

**Original setting.** In this conservative model a mode can grow exponentially from cycle to cycle even if the instantaneous restoring coefficient never changes sign. We obtain two bounds of the same order for the last unstable degree, with different constants. The revision focuses on fluctuations below that leading scale.

## Reproduction

Python 3.12 with assertions enabled. The finite checker alone requires only python-flint 0.9.0 (192-bit real balls). For the other scripts we used NumPy 2.5.5, SciPy 1.18.1, SymPy 1.14.0 and Matplotlib 3.11.2.

```sh
python verify.py cases.json
python audit.py
python connection.py
python figure.py
```

- [verify.py](verify.py) takes a nonempty JSON array of at most 200 rows of the form `[E, n, m, v, tag]`. The first four are integers. For input limits see `check`. Each of the m steps is enclosed by a polynomial residual bound. Acceptance requires the half-trace strictly between v/10⁸ and (v+1)/10⁸ and absolute half-trace strictly below 1 for `stable` or above 1 for `growing`. An inconclusive enclosure is a failure to certify. No classification of equality is attempted.
- [cases.json](cases.json) contains 16 examples, 10 growing. At energy 32 the seven consecutive degrees 45 to 51 alternate, starting with stable. The certified intervals are for particular degrees, not for the maximum over the infinite tail.
- [audit.py](audit.py) checks algebra, compares with full-period integration in physical variables via [physical.py](physical.py), then tries six altered rows. [connection.py](connection.py) tests the phase and signs in the Weber connection numerically. These comparisons are not interval proofs.
- [figure.py](figure.py) draws the finite example and the limiting density in (3). Rebuild the note from [layout.tex](layout.tex), the figure and source with Pandoc and TeX Live:

```sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.15in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
```

## Attribution

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposers, 50% each, including equal supervision and computing resources. OpenAI Codex (gpt-6.3-astra xhigh) assisted with search, derivation, code, verification and writing. [29 selected research and validation tool records](development.jsonl) are excerpts, not a full transcript.

Text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). The OpenRSI Foundation may archive and redistribute the pinned materials under these terms.
