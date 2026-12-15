# Canonical Frobenius retraction and the exact finite read for transient depth

Continue [the unramified eventual image and ramified staircases](https://github.com/eliottcassidy2000/math/blob/484c0821f9812debc27d97ccc8ef71ecba0c5e04/research/frobenius-lift-eventual-unramified-core-ramified-staircase.md). The [fixed-precision multiplication register](https://github.com/eliottcassidy2000/math/blob/d0aefb1171dde6a8703f42d76e68dc49b09c85fa/research/marked-multiplication-all-arity-denominator-slope-and-period.md) is a separate transport test. The additive Frobenius graph has a canonical stable part and a nilpotent shift; finite reduction can erase the duration of that shift altogether.

Let O be a finite Z_p-order in a finite étale Q_p-algebra A with a Frobenius lift φ. Let B be its eventual rational image and O_B=O∩B. For any sufficiently large m, φ^m(O)=O_B: it is contained in O_B by definition, and maps O_B onto itself since the restriction is an automorphism. Thus

    ρ=(φ|_(O_B))^(−m) φ^m : O → O_B

is a ring retraction independent of large m, commutes with φ, and is canonical. Its kernel I is an ideal; O=O_B ⊕ I as Z_p-modules. The action on I is nilpotent **as an additive map**; I need not be a nilpotent ideal in characteristic zero. Modulo p, I/pI is exactly the nilradical: it is killed by a power of Frobenius, and the quotient O_B/pO_B is reduced. More generally modulo p^k the nilradical is (I+pO)/p^k O; the transient direct summand remains I/p^k I, rather than the whole nilradical when k>1. These distinctions keep a map that kills a coordinate separate from multiplication on that coordinate.

## Exact hidden duration in the staircase

For the explicit r-register order with depths s_1>⋯>s_r≥1 write its transient entries as y_i=(x_i−a)/p^(s_i) in O_K. The induced φ sends y_i to p^(s_i−s_(i+1)) y_i in position i+1, with the last dropped. For 0≤j<r let

    μ_j = min_{1≤i≤r−j} (s_i−s_(i+j)),   μ_0=0.

Then the ideal of p-divisibility of the j-th iterate on the normalized transient lattice is exactly p^(μ_j). This is the minimum weight of a length-j path in the marked chain; a basis vector at a minimizing address attains it. The exact nilpotence index modulo p^k is

    min({j<r : μ_j≥k} ∪ {r}).

Because each depth step is positive, the μ_j increase strictly. Thus the full rational transient length r is visible in one finite quotient exactly when k≥s_1−s_r+1. Taking all depth differences at least k makes reduction modulo p^k erase the whole transient in one step, with arbitrarily large r. For a fixed r, different conductor profiles also have the same unmarked iterate-divisibility register: reversal of the ordered depth-difference word leaves every μ_j unchanged. But the marked first row recovers the differences by subtracting its consecutive path valuations. This distinguishes one globally identified coordinate path from a synchronized list of unmarked phases. It is not a proof that the scalar Project Zeros caller supplies any such lift or any arithmetic height inequality.
