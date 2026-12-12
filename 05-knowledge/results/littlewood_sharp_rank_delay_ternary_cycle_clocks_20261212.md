# The least clock that can hide a prime-power rank defect

This sharpens [the 48q-state ternary Smith example](https://github.com/eliottcassidy2000/math/commit/1dedbebe14ba47b19a72c830c33f9ae82f522b76): it is not just a witness, but the smallest possible when all torsion orders must also agree. The result concerns cycle type, not reconstruction of digit markings.

## Two sharp thresholds

Let both permutations have N states and all their cycle lengths powers of a fixed prime p. Write R(r) = rank over F_p of (P-I)^r and q = p^a for the smallest length at which their cycle multiplicities differ. Assume the clocks have the same number of cycles. Then:

* Their ranks first differ at r = q+1. The least N possible is p(p+1)q.
* If the torsion orders of the integral cokernels must also agree at every r >= 1, the least N rises to p(p+1)^2 q.

At the first threshold the two lists are p copies of q plus one of p^2q, versus p+1 copies of pq. At the second they are p copies of q plus p+2 copies of p^2q, versus 2p+1 copies of pq plus one of p^3q. Both pairs are unique at their respective thresholds up to interchange.

In particular, taking 27 as the first hidden length, ternary clocks need at least 324 states if only ranks and cycle counts are read, or 1296 states if all torsion orders must agree too. The second minimum compares 3 cycles of length 27 and 5 of length 243 with 7 cycles of length 81 and 1 of length 729. The ranks agree through 27 and separate by three at 28. The full Smith form at r=2 does separate these clocks; equality of torsion orders is strictly weaker.

## Proof

Over F_p a p-power cycle of length m has one Jordan block of size m for P-I, by the cyclic-module presentation F_p[t]/((t-1)^m). Thus R(r)=sum_m c_m max(m-r,0). The second difference at r=m is exactly c_m. With equal sizes and cycle counts, the rank difference is zero through r=q, and at q+1 it is the signed multiplicity difference at q.

Cancel common cycle lengths and divide the remaining lengths by q. Call the remaining state count M on each side. The lists now have disjoint supports, one contains length 1, and each has the same number k of entries.

For the first bound, if M >= p^3 the claimed lower bound already holds strictly. Otherwise only 1,p,p^2 can occur. The side containing 1 must contain p^2: without it the average is strictly less than p, while the other side has average at least p. Disjointness then forces the other side to contain only p. If t is the number of p^2 cycles, equality of mass gives k=t(p+1) and M=tp(p+1). Equality requires t=1 and no cancelled cycles in the original pair.

For the torsion restriction, an m-cycle has integral torsion order m^(r-1) in coker((P-I)^r). Indeed use Z[u]/(u^r,(1+u)^m-1); on the coordinates u,...,u^(r-1) the relation and its successive multiples are triangular with diagonal m, leaving the free constant coordinate untouched. Let F(x) be the signed difference in multiplicities, with exponent i denoting normalized length p^i. Equal counts, equal mass, and equal torsion orders give F(1)=F(p)=F'(1)=0, respectively. The last equation uses equal counts to cancel the original common exponent a. Thus F is divisible over Z by (x-1)^2(x-p). If F has degree at most 3, it is a nonzero integer multiple of this cubic. Its positive and negative coefficients yield the displayed witness and mass p(p+1)^2, or an integer multiple of that mass.

For p >= 3, a cycle of normalized length at least p^4 would already exceed the candidate threshold. For p=2 and M <=18, a cycle of length 16 can have at most two extra states on its side. With a remainder of 0, 1 or a single length 2, there are at most two cycles. A pair of positive lengths is determined by its sum and product, so an opposite list with equal count, mass and torsion cannot be different. The remaining possibility is (16,1,1); the opposite side would be three powers of 2 of product 16 and sum 18. Sorted exponent triples summing to 4 are (0,0,4), (0,1,3), (0,2,2), (1,1,2); only the first yields sum 18, and it is the same list. This excludes degree four even at equality.

Hence, for any N, a distinct rank profile of the same size and cycle count cannot first separate later than one past the largest p-power q with p(p+1)q <= N, or p(p+1)^2q <= N under the torsion restriction. These are actual worst-case horizons when such a q exists: pad the two extremal clocks by identical fixed points.

## Finite check and connection to marked lifts

An independent enumeration grouped partitions of N into powers of p by (N, number of cycles), then by (N, number of cycles, sum of cycle exponents). For p=2,3,5,7 the first collision sizes were respectively 6,12,30,56 without the torsion condition and 18,48,180,448 with it. The argument above is all-prime and does not rely on those checks.

[Euler's balanced-digit carry](https://github.com/eliottcassidy2000/math/commit/054ea9ebce932eee156ebcd8424aa0fd05cd505c) supplies p-power cycles whose lengths grow under nonsplitting lifts. This calculation describes a different question about such clocks: the read depth needed to identify a whole multiset of lengths without marked digits. The two budgets must not be confused. Ordinary rank of a relative permutation defect counts its moved cycle lengths minus its moved cycle count; ranks of *powers* can eventually separate entire prime-power length profiles. Nor does this assert that either extremal clock is realized by a fixed Collatz word or an elliptic Frobenius map.
