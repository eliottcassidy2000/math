# Stability of the two-clock inverse, and its critical-width failure

This makes [the joint wrapped-width theorem](https://github.com/eliottcassidy2000/math/commit/b85d738d0133f9b9bb86f4e63c36e0a78e3f46ea) quantitative for two incommensurable clocks. It also separates exact uniqueness at critical width from stability: singular atomless laws are uniquely identified there, but the inverse is not uniformly continuous in the interval discrepancy. A single rational period class behaves better at its endpoint.

For finite atomless signed measures, use the supremum of absolute masses of arcs on a circle or of intervals on the line (including the full domain). Write σ for the difference of two atomless probability laws on [0,L] and ε_P, ε_Q for their two folded arc discrepancies. Assume P/Q is irrational and P<=L<P+Q; the case L<P is already handled by one fold. Put G=P+Q−L>0. Let N be any integer such that the points jP mod Q for 0<=j<=N have maximum circular gap strictly less than G/2. Such an N exists by irrational rotation. Define M=ceil(2Q/G) and J=ceil(P/Q)+1. Then
```
   Δ_line(σ) <= ε_P + 2MN (ε_Q + J ε_P).
```
For the source's sawtooth profiles, [Heraclitus's inverse estimate](https://github.com/eliottcassidy2000/each-problem/commit/aba25723567795c8b8b4f1371e073d4fa75e4026) bounds ε_P by (1+2/(P ln 2)) times uniform profile error, and likewise for Q. The combined bound is explicitly sensitive to the support gap and the rotation's finite mesh; it is not claimed sharp.

## Recovering a nearly invariant measure from its hole

Lift σ modulo P into [0,P), obtaining λ with Δ_line(λ)<=ε_P. Put U=σ−λ. It is P-null and supported on [0,L], so exact support division gives U=(I−τ_P)V with V a finite signed atomless measure supported on [0,L−P]. Fold V to the Q-circle to get eta. It has an open hole of length G and
```
  Δ_arc((I−τ_P)eta) <= ε_Q + J ε_P .
```
Indeed, this is the fold of U. The preimage of any Q arc in [0,P) consists of at most J intervals of the lifted λ. These contributions have total absolute value <=J ε_P.

Every arc of length <=G/2 can be shifted by some jP, 0<=j<=N, wholly into the hole: the allowed interval for its translated start has length at least G/2, larger than the mesh's maximum gap. Its original mass differs from zero by at most N times the displayed discrepancy, by telescoping. Cutting any arc into at most M such small arcs bounds Δ_arc(eta). The support of V has length <Q, so its interval discrepancy equals or is bounded by the circular discrepancy via injective restriction to its support interval. Finally σ=λ+(I−τ_P)V costs one lift plus two intervals of V, proving the formula.

## Exact critical width is not uniformly stable for singular atomless laws

Take L=P+Q. The kernel already contains a nonzero absolutely continuous signed measure; for instance use (I−τ_P)1_[0,Q] dx. Its positive and negative parts have equal mass, so normalization gives two different absolutely continuous probabilities with identical folds. Approximate each independently by a singular atomless law in interval discrepancy: partition [0,L] into arbitrarily short bins and put each bin's original mass on a Cantor submeasure within that bin. The discrepancy bound is at most twice the largest bin mass, which tends to zero because the original probability has no atoms.

Each folded discrepancy tends to zero too, since a folded test arc has only finitely many lifts in [0,L]. The sawtooth profile differences then tend uniformly to zero by the forward bound. But the two approximants remain separated in line discrepancy by a positive constant. Exact uniqueness of the singular atomless model class at the endpoint therefore does not yield a uniform error modulus in those metrics. In particular a proof based only on the endpoint support and the singular/atomless property cannot justify arbitrarily accurate finite-data recovery without extra regularity.

## Rational-class endpoint contrast

Suppose all periods are m_i h and put D=deg lcm_i(1−X^m_i) as in [the rational-bank theorem](https://github.com/eliottcassidy2000/math/commit/5d27e248aac668fbe08302440c94d37c66b602a3). At support width Dh and with atomless laws, decompose each into D fibre measures on the open interval (0,h), one per strip jh+(0,h), 0<=j<D. Boundary points have no mass. For every test interval in (0,h), the observed fibre masses are obtained from the D columns by a *fixed* residue matrix A: row (i,r) sums j≡r mod m_i. A has full column rank, since a vector in its kernel is the coefficient sequence of a polynomial of degree <D divisible by every (1−X^m_i), hence by their lcm. Choose any real left inverse K. If ε is the worst folded discrepancy, each strip interval is recovered with error <=ε times that row's l1 norm in K. Any real interval meets each strip in at most one subinterval, so the full line discrepancy is <= ε sum_(j,k)|K_jk|. Thus this endpoint has a finite Lipschitz constant for all atomless laws, not just singular ones. For a single clock this reduces to the ordinary no-wrap identification up to its atomless endpoint.

## Archive and source checks

- [Marked Frobenius restrictions](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_f1_cohomological_frobenius_restriction_filtrations_20261210.md): information missing on a named face becomes an explicit restriction test. Here a literal open hole lets finite rotation tests kill a nearly invariant measure.
- [Extremal pinned Smith fibres](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/affine_smith_full_residue_extrema_and_typical_phase_20261210.md): uniformity over pinned residues is stronger than typical phases. The supremum inverse here similarly separates exact endpoint rank from worst-case conditioning.
- [Reduced versus multiplicity ghost fibres](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_f1_ghost_reduced_fibers_and_multiplicity_cube_20261210.md): pointwise observability can miss a family of nearby objects. Here endpoint null pairs outside the singular class create arbitrarily near aliases *inside* it.
- Fresh [Plasma arrival profiles L475–531](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/arrival_profiles.tex#L475-L531) adjusts the even-start contribution by a phase shift that is a whole multiple of the clock period. Identical folded phases under that shift do not imply stability or exact equality of arbitrary lifts. All statements here concern the phase law and observation error, not basin coverage or arithmetic descent.
