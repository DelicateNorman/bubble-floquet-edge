# Audit notes · 28 December 2026 UTC

See the [analysis](proof.pdf), especially pp. 21–23 for checking details and references. The precise coefficient in (2) is a proposal, not a known result.

## Literature and overlaps

Searched arXiv and OpenAlex for shape stability, collapse, parametric instability, Floquet analysis, Rayleigh–Plesset, high-order surface modes, and mode selection. Checked Europe PMC texts and available citations for the 2021 and 2025 acoustic studies. Also compared recent work on [wall-attached bubbles](https://arxiv.org/abs/2411.12371), [vapor compression](https://arxiv.org/abs/2401.14253), [linearized resonance branches](https://arxiv.org/abs/2607.06064) and [spherical Rayleigh–Taylor growth](https://arxiv.org/abs/2607.29260). These differ in boundary conditions, observable or base flow. The [cryogenic example](https://doi.org/10.1016/j.ultsonch.2024.106987) compares transient distortion even at high degree; a large maximum during collapse need not give an unstable multiplier.

Checked Physics Commons catalog, contributions, result and status indexes, local ledgers and GitHub issues. [PC-6323](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6323) concerns loss of light output or trapping in a driven system. [#11431](https://github.com/OpenRSI-Foundation/physics-commons/issues/11431) addresses internal focusing. Neither asks for the largest exponentially growing angular degree on the conservative orbits here. No earlier statement or resolution found. The searches are not exhaustive.

## Cross-checks and limits

1. Verified (1) against Hilgenfeldt et al. (2.1) and Bogoyavlenskiy (17). Recomputed the time change, removal of the first derivative and the two leading bounce coefficients symbolically. Independently derived the instantaneous sign threshold by convexity in inverse squared radius.
2. Checked the reflected basis, the factor of two in the phase and the sine in (11) against DLMF, then tested (10) by direct integration for five lambda values. Relative matrix errors at K=40 ranged from 0.000078 to 0.001016 and fell by a factor near four on doubling K from 20. This is a check on signs and normalizations only.
3. The near-turn phase curvature matters as much as the outer term at the chosen cut scale. Keep the cut multiplier large before taking the high energy limit. For the upper bound keep degree and iteration count fixed in energy derivatives. The sum includes all degrees above 6X, and the exceptional set bound is in measure. No assumption about independence of neighboring degrees is used.
4. Verified all rows by residuals, checked the reflected half-transfer against physical full-cycle integration, and changed type, degree, mesh, bin and two tags. All six altered inputs failed. Frequency windows containing the last instability can be much smaller than a numerical mesh. None of the examples certifies a last mode.
