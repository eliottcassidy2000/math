# Follow-on: strongest deterministic plant and exact-marginal phase probes

This extends [the cycle-signal note](README.md). Results below are proved,
with finite exact controls. None establishes approximate average-case
permanent hardness.

## 1. Exact extremum in a Frobenius or total-variation budget

For the coefficient C_k of t^k in per(G+tA), the previous note gives
E|C_k|²=(n−k)! times the sum of squared permanental k-minors of A.
If ||A||_F≤r, the sharp result is
~~~
sup_A E|C_k|²/n! = (n)_k (r/n)^(2k),   0≤k≤n.
~~~
The flat matrix (r/n)J attains all degrees at once. Indeed, for each
k-column set S put s_j=Σ_i|a_ij|². The fixed-column
[Carlen–Lieb–Loss inequality, Thm. 3.1](https://arxiv.org/abs/math/0508096)
bounds its sum over row sets by
binom(n,k)(k!)² n^(−k) times ∏_(j∈S)s_j. Summing over S and using
Maclaurin on Σ s_j≤r² gives at most (n)_k²(r/n)^(2k) for all minors.
Flat matrices realize equality. For r>0, k≥2, the equality conditions
in the fixed-column inequality and in Maclaurin force equal column
norms, rank one, and constant entry modulus. Thus the only optimizers
are flat matrices up to row and column phases (signs in the real case).
For k=1 all matrices of Frobenius norm r optimize.

Orthogonality across degrees gives the same exact fixed-t extremizer
for any degree band, with normalized band energy the sum of
(n)_k(|t|r/n)^(2k) over that band. This gives an exact extremum under
a total-variation constraint as well: a shift of Euclidean size u has
TV 2Φ(u/2)−1 in the real standard ensemble and 2Φ(u/√2)−1 in the proper
complex standard ensemble. This follows by integrating the likelihood
ratio threshold half-space in the mean direction. In particular the
strongest deterministic additive plant for this energy statistic is
the flat bias, not a sparse encoding of a hard input. This is not an
extremal statement about pointwise errors or arbitrary couplings.

## 2. Two individually exact Ginibre queries

Let X,Y be proper standard complex Ginibre with independent cell pairs
and cell correlations r_e=E[Y_e conjugate(X_e)], |r_e|≤1. For example
Y_e=r_eX_e+sqrt(1−|r_e|²)H_e with H independent. On two independent
uniform permutation matchings σ,α, consider the alternating components
C of their union, including shared edges. Put
~~~
z_C = ∏_(e in α|C) r_e · ∏_(e in σ|C) conjugate(r_e).
M(r) := E[ |per(X)|² |per(Y)|² ]/(n!)²
     = E_(σ,α) ∏_C (1+z_C).
~~~
Wick expansion: fix the two unconjugated matchings. The two conjugated
matchings must use exactly the same multiset of cells. On a nontrivial
component there are two assignments of the conjugated labels, preserving
or exchanging them, with weights 1 and z_C. On a shared edge the scalar
mixed fourth moment is 1+|r_e|². Independence then gives the product.
Subtract 1 for covariance of the intensities normalized by n!.

A sample of the product has absolute value at most 2^c, with c the
number of cycles of a uniform relative permutation. The insertion
recurrence gives E4^c=binom(n+3,3). Thus median-of-means on its real
part gives additive error ε with failure probability ≤δ using
O(n³ ε^(−2) log(1/δ)) samples at O(n) arithmetic per sample. Bounded
precision suffices as well: fixing any sample, approximating each
r_e to O(log(n/ε)+n) bits makes the worst-case product error O(ε).
This estimates a joint statistic of permanent intensities *without*
finding any individual permanent. It is not a hardness result.

As a homogeneous check, if r_e=ρ, put a=|ρ|². A relative cycle of length
l contributes 1+a^l. The cycle index in a formal variable x is
exp(Σ_(l≥1)(1+a^l)x^l/l)=(1−x)^−1(1−ax)^−1. Hence M=Σ_(j=0)^n a^j.
See [Kalai–Kindler](https://arxiv.org/abs/1409.3093) for the uniform
Gaussian noise context.

### Exact invariants of phase switches

When |r_e|=1, z_C reads the alternating phase around C. Row or column
phases cancel. The full intensity correlation attains M=n+1 **if and
only if** all |r_e|=1 and r_ij=u_i v_j for unit phases u_i,v_j.
To prove it, bound the real part of each sampled product by 2^c.
Saturation of its expectation requires saturation for every pair
σ,α. Pairs with σ=α force all entry moduli one. Pairs whose relative
permutation transposes two rows force the alternating phase on every
2×2 square to be zero. Anchoring one row and one column then yields
the factorization, or conversely the factorization multiplies every
permanent monomial by the same phase. This is the precise gauge
analogue of an invisible tile change.

**One actual cell switch.** If all entries have correlation one
except one cell with correlation r, then
~~~
M=n+1 − (1−|r|²)/n − ((n−1)/n)(1−Re r).
~~~
Both matchings contain the cell with probability 1/n²; the other
components then have E2^c=n, and the shared-edge loss is (1−|r|²)/n.
If exactly the first matching contains it, the weighted expectation
of 2^c with the relative permutation not fixing that row is n−1
(subtract 2E2^{c_{n−1}}/n=2 from n+1). Include the factor 1/n that
the first matching hits the cell, replace its one component weight
2 by 1+r or 1+conjugate(r), and combine the two directions. For a
sign flip this gives intensity covariance loss 2−2/n, independent
of where the cell is. The nonuniform pattern is detected by the
cycle phases, not by where it is drawn on a grid.

## 3. Why a third copy is not just another alternating-cycle factor

For p identical copies of the Ginibre intensity, fix the p
unconjugated matchings and take their union as an edge-labelled
p-regular bipartite multigraph. Wick counts its ordered decompositions
into p matchings. For a given ordered list of conjugated matchings
with the same unlabelled cells, there are d_e! assignments to the d_e
labels of each repeated cell, exactly its Wick weight.

For p=2 the decomposition count is 2 per alternating component.
For p=3 it is already exponentially large for every such graph:
with adjacency multiplicities B, the first matching has per(B)
choices. By the [van der Waerden permanent bound](https://arxiv.org/abs/math/0504397)
for doubly stochastic B/3, per(B)≥3^n n!/n^n. Removing any first
matching leaves an even 2-regular bipartite multigraph, so at least
one ordered decomposition remains. Averaging gives
~~~
E[ (|per(X)|²/n!)³ ] ≥ 3^n n!/n^n.
~~~
By Stirling this grows exponentially, unlike the two-copy n+1.
This elementary bound is included as a method boundary, not a
claim to a new asymptotic moment estimate: the polynomial variance
argument above does not extend just by treating third-copy choices
as a bounded number of independent switches per alternating cycle.
For a harder exact-marginal probe, the next question is how to isolate
a signal in a higher-order joint observable without averaging away
the payload or relying on an exponentially large intensity moment.

Replay: [followup.js](followup.js), [receipt](followup-receipt.txt).
