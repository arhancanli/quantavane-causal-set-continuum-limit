# The continuum limit of the four-dimensional causal set action in regions without null conjugate points

**Arhan Canli** (Quantavane). Preprint, version 1.4, 24 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed, and not checked by anybody outside the project. The proofs are not formalized in a proof assistant.

In causal set theory spacetime is a discrete partial order. Benincasa and Dowker (2010) gave a discrete d'Alembertian and an action for four dimensions. This paper is about their mean over random sprinklings of density ρ into a globally hyperbolic spacetime, for ρ → ∞. It is the counterpart of [Light-cone cusps and the continuum limit of the causal set d'Alembertian in four dimensions](https://github.com/arhancanli/quantavane-causal-set-caustics), which shows that the limits can fail at cusps of a light cone. For the action this was found before us, for another spacetime, in the public repository [q5m-ai/causal-sets](https://github.com/q5m-ai/causal-sets) (13 October 2026).

## Results, all for d = 4
1. **Theorem 1.** Fix a point x and a smooth field φ with compact support. If no point on the boundary of the past of x, inside the support of φ, is conjugate to x along a null geodesic, then the mean of the d'Alembertian tends to (□ - R/2)φ(x). Any number of sheets of the light cone may cross. No rate, no uniformity in x.
2. **Theorem 2.** Let M = J⁺(P) ∩ J⁻(Q) be compact, P and Q each a point or a spacelike Cauchy hypersurface. The mean action tends to 1/ℓ² times the integral of R/2 over M plus the integral of coth θ over the joint, under three hypotheses:
   - (H) no pair of points y, x of M with y ≤ x, not y ≪ x, is conjugate along a null geodesic;
   - (K) if P and Q are both points, no null geodesic joins them;
   - (J) every point of the joint lies on only one null geodesic from P, if P is a point, and to Q, if Q is a point; two hypersurfaces are transversal at the joint.

   In d = 4 and for these regions, under (H), (K) and (J), this is the limit conjectured by Dowker, Liu and Lloyd-Jones ([arXiv:2501.00139](https://arxiv.org/abs/2501.00139), Conjecture 1').
3. **Theorem 3.** The volume of a thin causal interval is U² times a smooth positive function, up to U = 0, where U vanishes to order one on the light cone.
4. **Examples.** (H), (K) and (J) hold for all causal intervals in convex normal neighbourhoods, in simply connected flat or hyperbolic Friedmann spacetimes and in de Sitter space. For compact regions between two disjoint or transversal Cauchy hypersurfaces they hold in every Friedmann spacetime with flat or hyperbolic space or a quotient of it, and in every universe with space S³/Γ, Γ not trivial, whatever its lifetime.

## The idea
The four coefficients 1, -9, 16, -8 cancel every contribution of the light cone whose shell volume has the powers v^(1/2), v and v^(3/2). Where k sheets cross without focusing, the volume of the interval is a sum of k squares, and three different null directions in four dimensions are always linearly independent. This gives exactly these powers, however many sheets there are. A cusp adds the power v^(9/7), which is not cancelled.

## What it does not say
- Only d = 4, only means over sprinklings. Nothing about fluctuations or single causal sets, no rate of convergence. (For the action of regions without null conjugate pairs and in strict general position a rate, O(ρ^(-1/4)), is in the later paper [causal-set-action-at-cusps](https://github.com/arhancanli/quantavane-causal-set-action-at-cusps), Theorem 3.)
- The boundary is one point or one smooth hypersurface on each side. Not covered: causal intervals whose ends are cut off, kinks and corners inside a boundary, timelike boundaries. The examples from which Conjecture 1' was inferred (lozenge, triangle, cone) have kinks and are not covered.
- If P or Q is a point, its light cone may have crossings inside the region but not at the joint. That case is treated in the later paper [causal-set-action-at-cusps](https://github.com/arhancanli/quantavane-causal-set-action-at-cusps) (Theorem 3), if the differentials of the functions that describe the sheets at the joint are linearly independent. The same paper has the behaviour of the mean action at cusps, for regions in general position.
- (H) is sufficient. We do not claim that it is necessary.

## Earlier work
- The conjecture: D. M. T. Benincasa (thesis, 2013), F. Dowker ([arXiv:2007.13206](https://arxiv.org/abs/2007.13206)), Dowker, Liu and Lloyd-Jones (arXiv:2501.00139).
- Theorem 1 when every point of the light cone lies on a single null geodesic and the volume has a suitable expansion: Belenchia, Benincasa and Dowker ([arXiv:1510.04656](https://arxiv.org/abs/1510.04656)). Fields with small support, other operators and dimensions: Belenchia ([arXiv:1510.04665](https://arxiv.org/abs/1510.04665)).
- C.-D. Pfeiffer (Higher curvature terms for causal sets, master's thesis, University of Copenhagen, 2022, Chapter 3): a written proof of the limit of the d'Alembertian in curved spacetimes of arbitrary dimension, for fields with compact support, in null Gaussian normal coordinates along the light cone. Crossings of the light cone and conjugate points are not discussed there.
- The value of the smooth function of Theorem 3 on the light cone: T. G. Hamilton, equation (17) and Lemma B of [zenodo.23851815](https://doi.org/10.5281/zenodo.23851815) (1 November 2026), for small diamonds in every d ≥ 3.
- Flat causal intervals: Buck, Dowker, Jubb and Surya ([arXiv:1502.05388](https://arxiv.org/abs/1502.05388)). Small curved ones, to leading order: Machet and Wang ([arXiv:2007.13192](https://arxiv.org/abs/2007.13192)).
- d = 4 with the weight coth θ: the public repository [q5m-ai/causal-sets](https://github.com/q5m-ai/causal-sets) (September to November 2026) has on its main branch a Lean proof for flat regions with two spacelike faces and written proofs for a flat light cone above a spacelike face and for one conformally flat metric. We have read these files; we have not compiled the Lean code.
- d = 4, classes of curved metrics: the branch [issue-81-general-coverage](https://github.com/q5m-ai/causal-sets/tree/issue-81-general-coverage/notes) of the same repository (October 2026) has written proofs of the limit for regions between two spacelike faces in all flat spacetimes, in plane waves, in metrics whose long thin causal intervals lie in conformally flat patches, and in -dt² + h with h complete, simply connected and of curvature ≤ 0; and for a light cone above a spacelike face in conformally flat metrics. It also has the part of the action from nearby pairs for general metrics, and a counterexample to the conjecture ([pull request 164](https://github.com/q5m-ai/causal-sets/pull/164), 13 October 2026): with null conjugate points the mean action of one slab behaves like -D ρ^(3/14). We have read the statements and not checked the proofs. Its list of open cases names general metrics in d = 4.
- Joints with corners and light cones with several sheets, in flat space and in metrics conformal to it: the same branch, notes of 13 to 17 October 2026 (pull requests [168](https://github.com/q5m-ai/causal-sets/pull/168), [170](https://github.com/q5m-ai/causal-sets/pull/170), [179](https://github.com/q5m-ai/causal-sets/pull/179) and [184](https://github.com/q5m-ai/causal-sets/pull/184); `regular-null-front-limit.md`, `null-tangency-matching.md`, `null-floor-level-matching.md`, `null-complete-gluing.md`): any past set above a spacelike face, with finitely many sheets in general position and in every d, tangencies, and regions whose boundary consists of null polyhedra. Credit for the notes of 16 and 17 October was missing here up to version 1.2.
- Flat causal intervals cut by any achronal surface, in every dimension: Z. He, Causal-action boundary traces on null and achronal cuts, [zenodo.25036622](https://doi.org/10.5281/zenodo.25036622) (10 December 2026; the record has been removed from Zenodo since then, we know only its description). Missing here up to version 1.2.
- d = 2: anonymous record [zenodo.24749934](https://doi.org/10.5281/zenodo.24749934) (2 December 2026).

Beyond the classes of metrics named here we know of no earlier proof in d = 4 (search of 24 December 2026). Section 11 of the paper lists the places that were searched and those that were not reached. If you know other earlier work, please open an issue and it will be credited.

## Versions
- **1.4** (24 December 2026): pointers to [causal-set-action-at-cusps](https://github.com/arhancanli/quantavane-causal-set-action-at-cusps) for joints with corners, for a rate and for the action at cusps. The theorems, the proofs and the programs are unchanged.
- **1.3** (24 December 2026): credit added for earlier work on joints with corners (q5m-ai, 16 and 17 October 2026; Z. He, 10 December 2026). The theorems, the proofs and the programs are unchanged.
- **1.2** (24 December 2026): Remarks 1 and 3 of the paper now say what has been proved since in [causal-set-stability-at-cusps](https://github.com/arhancanli/quantavane-causal-set-stability-at-cusps) about the operators at cusps. The theorems, the proofs and the programs are unchanged.
- **1.1** (24 December 2026): the thesis of C.-D. Pfeiffer is credited. The theorems, the proofs and the programs are unchanged.
- **1.0** (24 December 2026): first version.

## What a reader should check
The proofs are by hand, and no theorem depends on a floating point computation. The central steps are Lemma 1 (the depth of a thin interval is U times a smooth function), Lemma 4 (the expansion of the shell volume with many sheets) and the case y₀ = p at the end of Section 7.

## Programs
Tested with Python 3.12: `pip install numpy==2.5.4`. Each program needs about two seconds or less on one core and ends with a line that begins with `RESULT`.

| Program | What it does | Control, must give the opposite answer |
|---|---|---|
| `exact.py` | the constants of Lemmas 7 and 8, the term -R/2, the joint term for a wedge, the five layers, in rational arithmetic | `exact.py wrong`: one changed coefficient |
| `joint.py` | flat regions in d = 4, coth θ up to 1.59, floating point | `joint.py control`: the area without coth θ is not the limit |
| `crossing.py` | R × RP³, light cones that cross: operator and slab action, floating point; `crossing.py five`: five layers | `crossing.py control`: a kernel that does not cancel crossings |
| `expanding.py` | the same for an expanding universe with another volume formula; a curved region with a joint; the formula of Theorem 3 | `expanding.py control`: the same |

`run_and_check.sh` runs a program and requires the expected RESULT line in its output. The workflow `Checks` runs everything.

## Use of AI
Artificial intelligence was used for assistance: in finding and writing the proofs, in the programs, in the literature search, in the internal checks and in the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
