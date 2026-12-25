# How fast can a nonsingular universe with quantum fields expand?

**Arhan Canli** (Quantavane). Preprint, 25 December 2026, version 2.0: `paper/main.tex`, `paper/main.pdf`. Not peer reviewed. Version 1.0 treated massless fields only; version 2.0 adds scalar fields with a mass and classical fields with a potential. The numbers of the theorems of version 1.0 have not changed.

## The question
Follow freely falling observers in an expanding universe into the past. If gravity is always attractive, their worldlines cross or end after a finite time (Hawking's theorem). A cosmological constant Λ and the negative energy of quantum fields can prevent this. How fast may such a universe expand, if it has no singularity?

## What was known before
- **S. W. Hawking** (1966): the theorem for attractive gravity. With Λ the expansion rate has to exceed (Λ/3)^(1/2); de Sitter space shows that this number is exact.
- **C. J. Fewster, E.-A. Kontou** ([arXiv:1907.13604](https://arxiv.org/abs/1907.13604), [arXiv:2108.12668](https://arxiv.org/abs/2108.12668)): singularity theorems from averaged energy conditions, with numbers. A cosmological constant and other matter with the strong energy condition fit into the first paper. The second one treats a quantised scalar field of any mass, without Λ; that the energy inequality holds on short times in its flat form is assumed there. **M. Graf, E.-A. Kontou, A. Ohanyan, Y. Schinnerl** ([arXiv:2209.04347](https://arxiv.org/abs/2209.04347)): a version with averages over regions of spacetime.
- **Fields with a mass.** The first inequalities for the strong energy condition of a quantised scalar field with a mass are due to **C. J. Fewster and E.-A. Kontou** ([arXiv:1809.05047](https://arxiv.org/abs/1809.05047)). The mass term stays in them as a quantity that depends on the state, and the bound is relative to a reference state; an absolute version is announced there. For the classical massive field **P. J. Brown, C. J. Fewster, E.-A. Kontou** ([arXiv:1803.11094](https://arxiv.org/abs/1803.11094)) proved such inequalities and a singularity theorem; see also Section 5.1 of [arXiv:1907.13604](https://arxiv.org/abs/1907.13604) and [arXiv:1904.00419](https://arxiv.org/abs/1904.00419).
- **C. J. Fewster, C. J. Smith** ([gr-qc/0702056](https://arxiv.org/abs/gr-qc/0702056)): the method for energy inequalities in curved spacetime. Our preprint on [singularity theorems](https://github.com/arhancanli/quantavane-semiclassical-singularities), version 3.3.1, not peer reviewed, has the inequality with explicit constants. The bound in this paper rests on its Theorems 14 and 34.
- **Bounces by quantum fields** are old: L. Parker, S. A. Fulling (1973, massive field); Ya. B. Zel'dovich, A. A. Starobinsky (1984, flat torus, Casimir energy and Λ; known to us only through [arXiv:2508.08747](https://arxiv.org/abs/2508.08747), [arXiv:2608.29556](https://arxiv.org/abs/2608.29556), [arXiv:2610.24905](https://arxiv.org/abs/2610.24905)); C. A. R. Herdeiro, M. Sampaio ([hep-th/0510052](https://arxiv.org/abs/hep-th/0510052), closed universe, minimally coupled massless field, with dust and Λ).
- **E.-A. Kontou, P. Meda** ([arXiv:2612.37425](https://arxiv.org/abs/2612.37425), 22 December 2026): homogeneous collapse with a conformally coupled field. Another kind of field; the paper compares the numbers.
- **A. Borde, A. H. Guth, A. Vilenkin** ([gr-qc/0110012](https://arxiv.org/abs/gr-qc/0110012)): a bound without any energy condition, which does not exclude a bounce.

## Hypotheses, all of them
1. A globally hyperbolic solution of the semiclassical Einstein equation with Λ ≥ 0.
2. Quantum fields: free; N massless ones (minimally coupled scalar fields and light, one Maxwell field counts as N = 2), and in Theorems 10 to 12 also minimally coupled scalar fields of any masses; any Hadamard state.
3. All other matter obeys the strong energy condition. (Corollary 13 admits a classical scalar field with a potential.)
4. A family of freely falling observers without rotation, whose worldlines do not cross.
5. The metric is regular on the time scale r along the worldline: the curvature and its first five derivatives are bounded in units of the curvature radius 2.6 r, and no light returns to the observer within the time r. (With light: eight derivatives, 3.5 r. With massive fields: six derivatives, 4.1 r.)

## What this paper proves
1. **Theorem 3.** If the worldline has no end in the past and is not crossed by its neighbours, the expansion rate, averaged over a time r, satisfies, where it is positive,
   **H² ≤ Λ/3 + 26.74 (1+δ) GN/r⁴** (units ħ = c = 1), with an explicit δ.
2. **Theorem 4.** If the observers orthogonal to a Cauchy surface all expand faster than this rate h, on average over the time r before the surface, then all worldlines before it are shorter than r + arcoth(H/h)/h, or the regularity on the scale r fails somewhere on the way.
3. **Theorem 6.** A version with windows that become shorter towards the past. The metric of the hot big bang model satisfies its conditions back to a temperature of about 6 × 10¹⁶ GeV N^(−1/4).
4. **Theorems 7 and 9, Corollary 8.** Nonsingular solutions: a flat torus with matter that is dust up to a small correction, one with another fluid, and a closed universe. Their expansion rate reaches the bound up to factors of 19 and 13 on the torus. So the constant 26.74 cannot be replaced by a number below 0.168.
5. **Theorem 10** (new in version 2.0). The energy inequality for a scalar field of any mass m in curved spacetime, with explicit constants and without a condition on m r. The term −(m²/2)⟨φ²⟩ stays in it.
6. **Theorem 11** (new). With massive scalar fields the bound is
   **H² ≤ Λ/3 + (26.74 G/r⁴) [N(1+δ) + Σ(qᵢ+δᵢ)] + (4πG/3) Σ mᵢ²⟨φᵢ²⟩_max**, with qᵢ ≤ 1 and qᵢ ≤ 39.8/(mᵢ r). The definition of ⟨φ²⟩ is a part of the theorem: another convention can differ by a multiple of the curvature scalar, and for heavy fields this matters.
7. **Theorem 12** (new). Without a bound on ⟨φ²⟩: in a universe with flat or open sections a nonsingular regular past above the threshold needs a time in which the mass terms make up more than a given share of the density, while the universe is still expanding. For a flat universe with today's rate and Λ and one field with a mass: if this share, averaged over the past, never was above one half, then the past is shorter than 43 billion years, or the metric was not regular on a scale r of 0.25 to 0.38 mm. That the share was limited is a hypothesis. For a true gas of particles Hawking's theorem already gives a better number, 21 billion years.
8. **Corollary 13** (new). A classical scalar field with a potential V ≤ V₀ adds 8πGV₀/3 to the bound, and this is exact: de Sitter space on a plateau reaches it, and a bouncing closed universe with V = m²φ²/2 comes as close as one likes.

## The size of the effect
One scalar field; r is chosen so that the quantum term is one tenth of H² − Λ/3.

| Start | window r | curvature radius | past no longer than | what it means |
|---|---|---|---|---|
| today, if the universe were homogeneous | 0.31 mm | 0.80 mm | 21.5 billion years | the past is shorter than this, or the metric was not regular on the scale r somewhere on the way; in the usual hot big bang this happens between 170 and 420 GeV, a few picoseconds after its beginning, and nothing singular happens there |
| last scattering | 1.5 micrometres | 3.9 micrometres | 650 000 years | the same at 2.5 TeV; that everything expanded at one rate is more than can be observed |
| 1 MeV | 0.41 pm | 1.05 pm | 1.5 s | a homogeneous hot gas is assumed |
| 100 GeV | 2.3 × 10⁻¹⁸ m | 5.9 × 10⁻¹⁸ m | 5 × 10⁻¹¹ s | the same, and an extrapolation |
| dust star of one solar mass at its horizon | 1.0 fm | 2.7 fm | 10 microseconds (future) | real matter at this density is not dust |

## What it does not prove
- It does not show that our universe began with a singularity. The theorem is an alternative, and the regularity is an assumption. Where it fails nothing bad has to happen.
- It says nothing against inflation, also not against inflation without a beginning. The height of the potential limits the rate, not the duration.
- Dirac fields and the Standard Model are not covered, and neither are massive vector fields, gluons, gravitons, interactions and curvature couplings. The numbers are for a simplified content of fields.
- For quantised fields we do not show that the factor 4πG/3 is the best one; for classical fields it is.
- The energy inequality for massless fields is quoted from our earlier paper, and the one for massive fields (Appendix A) uses two lemmas of it. That paper has not been peer reviewed. If the inequalities were wrong, the bounds would fall; the examples would remain.
- In the examples the metric and the state are fitted, and the other matter is what is left over. Their stability is not studied.

## Programs
Plain Python 3.9 or newer without packages. Each program ends with the line `RESULT ALL CHECKS PASSED`, or with `RESULT CHECKS FAILED` and exit code 1. Lines with "control" are wrong numbers or formulas that have to be rejected. `./run_and_check.sh python3 bound_numbers.py` and `./run_and_check.sh python3 massive.py` check the last line.

- `programs/bound_numbers.py`, less than a second. It recomputes the constants (exactly where they are rational), the sums over lattices, the expansion of the modes in the dust solution, the numbers in Theorems 6 and 9, and the table. No step of a proof rests on it.
- `programs/massive.py`, a few seconds, for Section 8 and Appendix A. It computes upper bounds for the functions Δ and l of Theorem 10 with upward rounding; the proof uses them. The rest are tests: the exact loss from curvature in de Sitter space and in the static universe R × S³ against the bounds, the bounce of Corollary 13, and the numbers in the text.

## Search for earlier work
What was searched and read is said in Section 1.3 of the paper. GitHub was searched with four general phrases. MathOverflow, HAL, OSF and other preprint servers were not searched. No statement on priority is made.

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`). Contact: arhan@quantavane.com
