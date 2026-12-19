# Pure higher-order dependence between marked residue tests

[Euler's two-quotient law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c0e123e91a57c846ae1ad6f27739915772cd5e78/research/euler-two-projected-reservoirs-joint-rank-law.md) says two marked tests can be independent even when they read the same physical columns. With k tests, *every proper subcollection* can be independent while the full family is not. For a single diagonal relation space, there is an exact one-dimensional sum for that extra dependence, including private banks.

Let all tests use d uniform shared columns in V over F_q. The i-th quotient has dual image U_i≤V* of dimension a_i; it also gets b_i uniform independent private columns. Let
    E=ker(⊕_i U_i → V*),        h=dim E
for the sum map, and assume that each coordinate projection α_i:E→U_i is injective. This says no nonzero relation can omit any test. The proper subcollections are jointly independent because their combined projection is onto. The entire remaining law depends only on (h,d,(a_i,b_i)): the relation is the common h-space embedded in each of the marked quotients, not merely an intersection. A scalar example uses the three functionals x, y, x+y; their dual lines are pairwise disjoint but satisfy a three-way relation.

Define μ_t=(−1)^t q^(t(t−1)/2), and let [h,t]_q denote a Gaussian binomial. Then
    Pr(all succeed) =
      Σ_(t=0)^min(h,d) [h,t]_q · Π_(j=0)^(t−1)(q^d−q^j)
       · μ_t^k · q^(−t(kd+Σ_i b_i))
       · Π_i Π_(j=t)^(a_i−1)(1−q^(j−d−b_i)).
The t=0 term is exactly the independent product. This form also simplifies the two-test calculation, where h=dim(U_1∩U_2).

## Möbius expansion through the named relation space

Choose prospective annihilators A_i≤U_i, dimensions u_i. On each shared column they prescribe Σ_i u_i−s equations, with s=dim(∩_i α_i^(-1)(A_i)), while each private column for i has u_i equations. Inclusion–exclusion on the subspace lattice weights each choice by Π_i μ_(u_i). To sum the shared factor q^(ds), count linear maps F_q^d→that s-dimensional space by their image T of dimension t: for each T there are exactly Π_(j<t)(q^d−q^j) such maps. Exchanging the order of summation leaves the h-space choice [h,t]_q and independent sums over A_i containing α_i(T). Each sum equals
    Σ_(A_i≥α_i(T)) μ_dim(A_i) q^(−(d+b_i)dim(A_i))
      = μ_t q^(−t(d+b_i)) Π_(j=t)^(a_i−1)(1−q^(j−d−b_i)),
by the finite q-binomial theorem in U_i/α_i(T). This gives the formula.

## Exact leading excess of simultaneous failures

Suppose all a_i≥1, every test individually has enough columns (d+b_i≥a_i), and h,d≥1. Because all proper subcollections are independent, inclusion–exclusion gives
    Pr(all fail) − Π_i Pr(test i fails)
      = (−1)^k [Pr(all succeed) − Π_i Pr(test i succeeds)].
The t=1 term dominates the bracket as q→∞. To see this, the t-term exponent is
    t((k−1)d + Σ b_i − h) − (k−2)t²/2 + k t/2.
Its increment through t→t+1 is (k−1)d+Σ b_i−h+1−(k−2)t, positive on the summation range: if d<h then every b_i≥h−d, and if d≥h the positivity is immediate. The first coefficient after multiplying by (−1)^k is +1. Thus the pure higher-order excess is exactly
    (1+O(q^−1)) q^(−[(k−1)d+Σ b_i−h+1]).
For three scalar tests x,y,x+y with no private columns, this gives the exact triple-failure probability q^(−2d), even though every pair is independent and the product of marginals is q^(−3d). For larger quotients the excess changes the leading exponent precisely when d>Σ_i a_i−h−k+1 (there is a coefficient tie at equality).

Archive routes: [named pairwise reads versus a hidden mixed direction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), [overlapping witness banks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md), and [whole registers over residue levels](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md). This is finite-field linear rank probability, not arithmetic or Frobenius descent.
