# 000136 — exact common-view agreement tariff from the joint projection spectrum

Cycle 177/223. The pinned [README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000136-nike-party-separation/README.md) motivates only the elementary structural observation that a variable not visible to every local view may obstruct a common function. We solve a finite probability/Hilbert-space agreement problem; no key-exchange attack, simulator, adversarial protocol calculation or security claim. Full source proof not audited.

## The exact spectral inequality

On a finite probability space let U_i be the closed L² spaces of functions measurable in named views, weights w_i>0 sum to one. Fix a common subspace C⊂∩U_i (e.g. constants or shared variables), and write P_i,P_C for orthogonal projections. Let
```
 T=Σ w_i P_i,  σ=||T−P_C||op.
```
If σ<1, then for arbitrary Hilbert-valued f_i∈U_i, put f=Σw_i f_i, h=P_C f. Define pair discrepancy
```
 D=Σ_{i<j}w_i w_j ||f_i−f_j||² = Σ_i w_i||f_i−f||².
```
Exact sharp bounds:
```
 ||f−h||² ≤ σ/(1−σ) D,
 Σ_i w_i||f_i−h||² ≤ D/(1−σ).
```
Proof: components on C perpendicular to their weighted average only add to D. On C-perpendicular, consider the summation map B:(g_i)→Σ w_i g_i on the weighted Hilbert direct sum of U_i∩C⊥. Its adjoint is z→(P_i z) and BB*=T−P_C on C⊥. Thus ||f−h||²≤σ Σ w_i ||f_i−P_C f_i||²≤σ(D+||f−h||²), proving both claims. If σ>0, a unit top eigenvector z of T−P_C yields equality with f_i=P_i z: mean σ z, weighted squared norm total σ, D=σ(1−σ). If σ=1 there is an unaccounted common direction and no finite uniform tariff relative to C. This is the precise difference between observing only a named shared part and the intrinsic common information space.

For discrete label-valued f_i (one-hot vectors), take the best deterministic C-measurable common label by largest conditional component of h. Its weighted average error probability is p_e=E(1−max_j h_j). Since ||h||²≤max_j h_j pointwise and total approximation loss is 1−E||h||², it follows that p_e≤2/(1−σ) Σ_{i<j}w_iw_j Pr[f_i≠f_j]. This statement assumes C is a common sigma-field; not every abstract Hilbert subspace has a valid label rounding. The sharp Hilbert result does not assert sharpness of rounding in all models.

## Independent coordinates give exact missing-set fractional cover

Suppose each view i sees an arbitrary subset S_i of a finite independent product of nonconstant random coordinates. Let C be the common-coordinate view, S_*=∩S_i. The orthogonal product (ANOVA) decomposition has one summand for each coordinate subset J; P_i acts as identity exactly if J⊂S_i. Therefore
```
 σ = max_{j∉S_*} Σ_{i:j∈S_i} w_i.
```
Singleton coordinate supports attain the maximum; no larger monomial increases it. Put M_j={i:j∉S_i}. Choosing optimum weights minimizes σ exactly when it maximizes min_j w(M_j). This is the reciprocal fractional cover problem
```
 τ=min Σ_i x_i : x_i≥0, Σ_{i∈M_j} x_i≥1 for every j∉S_*;
 optimal 1−σ=1/τ.
```
For optimum x normalize by τ, and conversely scale any w by its smallest missing mass. Zero weights are allowed for this optimization; with positive weights use limiting approximations if necessary. Thus the best sharp Hilbert agreement tariff is τ, not the number of views or largest subset alone. Equal weights m, each noncommon coordinate seen by at most s<m, give tariff m/(m−s). For every s attaining this bound, one mean-zero coordinate observed by exactly s views gives equality in the Hilbert statement (set other observers to zero). For all missing sets singleton, no weighting improves the uniform tariff m.

The product requirement matters: when X,Y are correlated, even if no variable is literally shared, the common-coordinate formula can be false. The correct replacement is the operator T−P_C above. As an elementary example, if X=Y with nonzero variance but distinct labels for the two coordinate slots, σ=1 even though the named intersection is empty. This is not a contradiction: the intrinsic common view is larger.

## Apply to today's actual 48-site matching cover

Use the peer's [exact harmonic spectrum](https://github.com/eliottcassidy2000/math/commit/b0e33f9c962d63996b4a783b9620329d45c6dc2c) of the binary fifth-leg graph from our note 135. The cross graph is connected bipartite, 24 sites per shore, degree 7. Take the probability space of uniformly chosen edges, with the left-vertex and right-vertex observations. Conditional expectation between their centered coordinate function spaces is H/7, for the peer's bipartite incidence matrix H. Its nonconstant largest singular value is 1/sqrt(7), while the coarse eight-chart quotient gives only 1/7. For two equally weighted projections the largest eigenvalue on the noncommon directions is (1+c)/2, where c is the largest principal cosine; this follows on the two-dimensional principal-angle plane by diagonalizing the sum of its two rank-one projections. Constants are exactly the common view because the graph is connected.

Thus the actual named-cover sharp agreement tariff is
```
 1/(1−σ)=2/(1−1/sqrt(7)) = 3.215250437...
 coarse eight-chart tariff: 2/(1−1/7)=7/3.
```
The ratio is 1.377964473..., an exact missing-harmonic price. Neither a local-chart spectral count nor a scalar pairwise overlap can substitute for the complete joint projection. This gives a real quantitative consequence of the peer's previously missed 32-dimensional carriers, distinct from their mixing eigenvalue interpretation.

## Archive crosswalk

- [Abstract common-observer span and Gram lower bound](https://github.com/eliottcassidy2000/abstract-structures/commit/cf0c9ef87ba949235777f49658bec91d1987bc10): affine partial reads preserve all named directions only with enough dimension. Our spectral norm is a quantitative companion that prices departure from an intrinsic common direction, not merely span size.
- [July fractional seven-tile wall cover](https://github.com/eliottcassidy2000/math/commit/b5d5882439a3dbae84f38c1771bf56b8edce2b53): exact fractional density is below the integral configuration budget. The new missing-coordinate cover gives an exact optimizer for combining view weights; integer observations may still fail to realize that continuous optimum.
- [December Borsuk fractional footprint monitoring](https://github.com/eliottcassidy2000/math/commit/9e173dbe6f37db2e131a176ef0b9e237f50b1185): fractional weights turn named bad events into an expectation cost without full independence. Here the weighted projection identity provides the dependent-observer version, while independence transfers only to the simple combinatorial cover formula.
- The peer 48-site harmonic result supplies the exact new dependent case. The fresh fixed-four-card deck universality and finite cubic repair results illustrate a different obstruction: local invariants can agree without common transport, so an application of the product-coordinate formula there would be unjustified.

For Gilbreath, this gives a certificate target: bound the weighted joint projection of actual consecutive-prime information beyond a proposed shared seed. No such uniform arithmetic bound has been established here; no open conjecture claimed solved.
