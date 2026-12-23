# Two-primary CRT shifts: exact exceptional coordinate classification

2026-12-23. Extends [cycle 000177 diagonal equal-label reserve and CRT obstruction](https://github.com/eliottcassidy2000/math/commit/5a365655bf68ddf971f0c41359d0e168c9598128). That proof establishes a global full-order subset for at most two distinct primes; the prescribed-coordinate maxima h_i in its exact reserve product need a local theorem. Here that issue closes completely at two primary components.

Let a_1,...,a_n generate a finite abelian group of exponent E=p^A q^B with distinct primes p,q and A,B>=1. Write
   u_i = p^(A-1) pi_p(a_i),   v_i = q^(B-1) pi_q(a_i)
in the elementary abelian top layers. A subset sum has full order E exactly when its sums of u and v are BOTH nonzero. Put h_i=max_(C containing i) ord(sum_(j in C) a_j).

## Exact classification

There is at most ONE index i with h_i<E. Moreover such an index exists iff, after possibly exchanging the primes and permuting the indices, the nonzero top-layer rows are exactly one of the following two lists:

    (u,0), (-u,v),                         u!=0, v!=0;
    (u,0), (-u,v), (-u,-v),                 u!=0, v!=0.

All other rows have top projection (0,0). The unique deficient index is the first row (u,0). In characteristic two the minus sign simply equals plus, so the second list can have equal last two top rows. Lower-layer data are arbitrary subject to the stated exponent.

Consequently the simultaneous-subset decrement good fraction on the cube [0,M-1]^n is either (1-E/M)_+^n, or
    (1-E/M)_+^(n-1) (1-h_i/M)_+
with exactly one exceptional coordinate. In that case max(p^A,q^B)<=h_i<=E/min(p,q). The exact h_i within this interval can depend on lower-layer cancellation, but at the top there is no other source of local failure.

## Proof

If (u_i,v_i) is nonzero in both entries, its singleton works. If it is zero in both, there is a full-order subset of the OTHER entries: if no singleton has both nonzero, take one row nonzero only in u and one only in v. Add i without changing top sums. Thus a deficient i has, after exchanging labels, (u_i,v_i)=(u,0), u!=0.

At least one free row has v_j!=0 because q^B is part of the exponent. If h_i<E, every such j must have u_j=-u, since the pair {i,j} otherwise works. Further, any other free k with v_k=0 must have u_k=0: otherwise {i,j,k} has both sums nonzero.

Suppose at least two v-active free rows j,k. Their u sum with i is -u, nonzero. Therefore failure forces v_j+v_k=0 for EVERY distinct pair of v-active rows. If there are at least three such rows this forces all their v values equal and nonzero in characteristic two. Then the other primary characteristic p is odd, and choosing any three v-active rows with i gives v-sum v!=0 and u-sum -2u!=0, contradiction. Hence there are only one or two v-active rows; in the latter case their v's are opposite. This is precisely one of the displayed lists.

Conversely in either list, any subset containing i and no additional active row is missing v; adding one additional active row cancels u; adding both (if available) cancels v. Zero top rows change neither. No full-order subset containing i exists. Every other nonzero row has both entries nonzero, and every zero row can be appended to its singleton, so all other indices are good. Bounds on h_i follow since singleton i has order at least p^A, pair {i,j} order at least q^B, and every deficient subset loses at least one top prime power, hence order divides one of E/p, E/q.

The smallest local exception occurs already at modulus 6: coefficients 3 and 1 have top rows (1,0),(1,1) and the first index sees orders 2 and 3, not 6. With coefficients 3,1,5 the second top-list form occurs; the same first index is deficient. In contrast global full-order failure begins at modulus 30, as the earlier proof showed. This makes the local-versus-global distinction exact.

## Arithmetic crosswalk

* [July coprime-lens CRT stratification](https://github.com/eliottcassidy2000/math/commit/f18a751d054d177d5084dd64f88c77fc11f89e76): prime-local capacities combine globally except for a single prescribed witness at two prime shores. The third-slot repair proof uses the fact that the two characteristics differ.
* [Adaptive signed multiplication-wedge atlas](https://github.com/eliottcassidy2000/math/commit/d77fc082155b18b85627a69f48760b76e3beab6f): this is a precise CRT seam where both available named shifts fail to share an anchor even though an unmarked global shift works.
* [Pollock common-shift anchors](https://github.com/eliottcassidy2000/math/commit/06e70edaa77d7979663139f73c7d6894731dfcf4): simultaneous shifts have an exceptional marked direction; the two possible small top-layer patterns identify when a common anchor is genuinely missing.
* The 2,3 and 2,3,5 threshold concerns prime-component support, not degree-two/three Moore graph equivalence. It supplies a concrete small obstruction for a modular dynamical certificate, but does not establish Collatz or Pollock.

The classification uses only elementary primary-layer arithmetic and holds for arbitrary finite abelian groups of two-prime exponent, not merely cyclic groups.
