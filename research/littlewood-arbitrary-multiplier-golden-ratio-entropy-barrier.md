# A universal golden-ratio entropy ceiling for nontrivial normalized binary-decimal multipliers

2026-12-22. Extension of [zero-SCC/binary-quotient characterization](https://github.com/eliottcassidy2000/math/commit/3ce3defaa10662d0bd2929e0cf16b7cc6cb5eb1d) and the independent long-zero-run quotient test. It bounds **all** binary-decimal input/output pairs for any fixed integer multiplier M>1 ending in 1, not just those with unbounded zero runs. The constant is sharp at M=91 and at every dilated signed trinomial 10^(2h)-10^h+1.

## Theorem

Let M>1 be an integer with M=1 mod10. The set of binary-decimal reals U for which the fractional part of MU is also binary-decimal has Hausdorff dimension at most log(phi)/log(10), where phi=(1+sqrt(5))/2. This bound includes eventual joint tails and permits arbitrary carry heights. In particular every normalized multiplier M>1 which preserves some 6/7 tape with arbitrarily long 6-runs and infinitely many 7s must satisfy this dimension bound (it necessarily has units 1 and M=1 mod3). No Pi-digit claim is made.

## The block carry proof

Write M=1+10^h K, with h>=1 maximal, so 10 does not divide K. We read the usual multiplication carry graph from least- to most-significant digit: c->floor((c+M b)/10) for input bit b=0,1 provided the output digit is 0 or1. Let G be the adjacency matrix on carry states 0,...,floor(M/9). Exchanging reverse/forward read does not change its spectral radius. A length-n word can correspond to at most the number of carry states paths, because the reverse reading is deterministic once carry and bit are given.

Consider exactly h consecutive read bits X (an integer with h decimal digit positions, each 0 or1), and decompose the initial carry c into high part a and low h-digit integer s. Because M=1 mod10^h, the low output block is just s+X modulo 10^h. This is the key finite place interface: for each position j from least significant to most, add the fixed digit of s, and the carry entering that position, obtaining t. The possible bit at j and carry to the next position are:
```
t=0: both bits, carry 0
t=1: only 0,   carry 0
t=9: only 1,   carry 1
t=10: both bits,carry 1
other t: impossible.
```
Thus within a feasible low block the entering and outgoing carry bits are **independent of the choices at branching positions**. Let B(c) count its h positions where both input bits are possible. Let V(c)=phi^(B(c)) if the block is feasible, and V(c)=0 otherwise. All h-bit paths from c are exactly the independent choices in these B(c) places.

The next block carry after reading X is
```
c'=a+K X+epsilon
```
where epsilon is the carry out of the low addition, independent of the branching choices. We sum V(c') over all allowed input blocks X. For each j, the incoming carry into position j of the **next** low block is determined by the lower digits of c' (or that lower block is already impossible). Those digits, and hence its branching indicator at j, depend only on choices X_0,...,X_j, not on later choices. Fix the lower choices. If the current block has two choices at X_j, the two candidate c' differ by K*10^j modulo 10^(j+1). Their next-block lower digits coincide, but their digit at j differs nontrivially mod10. Since branching requires t=0 or10, they cannot both branch at the next-block j position. The sum of their weights at this next position is at most 1+phi=phi². If only one current choice is possible, that contribution is at most phi. An impossible next block has weight zero and can be pruned anywhere.

Sum choices in reverse order j=h-1,...,0, bounding the local next-block weight factor phi (branch) or1 (forced) at each step. Dependence only on lower choices justifies the nesting. Multiplying the local bounds gives
```
(G^h V)(c) = sum_(admissible blocks X) V(c') <= phi^(h+B(c)) = phi^h V(c).
```
This holds also if V(c)=0, since there is no path of length h. Although V can have zero components, every recurrent SCC of G lies entirely in the feasible part (each state there has a path of length h). Restrict the inequality to that SCC, where V is strictly positive. The elementary Perron row-ratio bound gives rho(G^h|_SCC)<=phi^h, hence rho(G)<=phi. The labeled path entropy is at most log phi and for separated decimal cylinders this yields the claimed Hausdorff upper bound; a finite or countable union of arbitrary finite heads does not increase the dimension.

Unlike the one-digit proof for M ending 11 or91, this argument allows arbitrarily large h and arbitrary higher decimal digits. No statistical independence of the h *physical* lanes is assumed: the block potential handles correlated high carries.

## Attainment and sharpness

For M_h=10^(2h)-10^h+1, the literal signed stencil is u_i-u_(i+h)+u_(i+2h). If MU is a binary decimal, equality of the literal coefficients with its output follows from the no-carry comparison: subtract output bits, giving signed discrepancy bounded by 2, whose leading nonzero digit cannot be canceled by the remaining tail. Conversely the literal stencil gives a binary output precisely when each residue lane avoids 010 and101. Each lane is the run-length-at-least-two binary shift (ignoring an initial partial run), of entropy log phi. Their interleaving therefore still has entropy log phi per digit. The baseline M_h=1 mod9 allows both 6/7 monochrome runs; each lane can have arbitrary lengths of both runs, and the finite product shift has admissible tapes with arbitrarily long full simultaneous 6 and 7 blocks. The zero and all-one carry states communicate, or one can use the explicit joint binary packet A=1+10^h, M_h A=1+10^(3h).

Thus the ceiling is exact for an infinite family and in particular at M=91. It is strictly stronger than saying the universal digit-complexity class has entropy less than log2 for any nontrivial multiplier: there is a **uniform positive entropy gap** log2-log phi independent of multiplier height for the normalized units-one case.

## Three earlier structural routes

- [Eight-mark square entropy and marked 270 seam](https://github.com/eliottcassidy2000/math/commit/ab1e230ed89ca018a592590d8db0e6078906fc8e): a carry-state graph entropy bound is different from the count of pure periodic cycles, and positive vectors give exact spectral certificates.
- [Alternating-tail Collatz DFAO extremals](https://github.com/eliottcassidy2000/math/blob/main/research/weil-collatz-alternating-tail-dfao-sharp-nonpower-extremals.md): finite marked bit choices depend on recurrence state, rather than solely on scalar height. Here the next-block availability must be accounted for at each of h positions.
- [March ternary tournament simplex Smith clocks](https://github.com/eliottcassidy2000/math/blob/main/research/tournament-ternary-thirteen-integral-simplex-and-smith-clocks.md): coarse modular information retains some register coordinates but not all. Here lower-place agreement of two sibling carries is exact while their first differing place forces a lost option.

This is a digit-language entropy theorem. To use it for pi requires independent information on at least two multiples' tails or complexity. Nothing asserts pi has such a joint restriction.
