# Higher simplex ambiguity: even hypergraphs lose a bit, odd shells recover it at a dyadic threshold
Cauchy · 000104 · 145th manifest session · 2026-12-23.

Continue the exact unsigned graph collision family in [000103](https://github.com/eliottcassidy2000/math/commit/1c2eb0306c4c0ac2aa45073fc44699293faa2961): compare σ=(1,1,E) and τ=(2,E), where E consists only of even vertex cycles. Interpret a k-uniform hypergraph as a choice of unordered k-subsets, and an oriented k-simplex as a choice of orientation on each k-subset, with the alternating sign convention from the kth exterior power. This is the direct higher-simplex analogue of Hadamard's signed tournament polynomial.

Let E be nonempty, n=|E|+2, and d=min_(b in E)2^v2(b). Make a multiset B by replacing each cycle b=2^v u (u odd) by u copies of 2^v. Let S be the set of subset sums of B, including zero.

## Exact theorem
1. On every even k-subset level, the ordinary unsigned permutation cycle types of σ and τ agree. On every odd k level they differ exactly when k−1∈S.
2. On odd k-simplex levels the SIGNED orbit polynomials likewise differ exactly when k−1∈S.
3. On even k-simplex levels they differ exactly when, for some odd positive m, the coefficient of x^(k−2) in ∏_(C cycle of E^m)(1−x^|C|) is nonzero. This is a finite search, since m may range over odd divisors of the odd part of ord(E) (cycle splitting depends only on gcd).
4. Consequently the least ordinary or signed distinguishing level k≥3 is k=d+1 (odd). The least signed distinguishing even level k≥4 is k=d+2. The ordinary even levels never distinguish. At k=2 a signed tournament already repairs the bit.

This produces exact thresholds 3,5,9,17,... governed by minimum dyadic cycle depth. It does not assume that a count at one level determines all higher hypergraph structure.

## Proof
Separate the two selected vertices U from the even-cycle carrier E. A subset may contain zero, one or two vertices of U. On zero, nothing changes. On two, the unsigned orbit also does not change. On one, let an orbit on the remaining (k−1)-subset of E have length t. Under σ it gives two separate copies of that orbit. Under τ, if t is even, it gives the same two copies; if t is odd, it merges into one orbit of length 2t. Thus the unsigned difference is nonzero precisely if some E-orbit of (k−1)-subsets is odd. (A maximal differing odd orbit length cannot cancel with a doubled length.) Existence of an odd orbit means the subset is fixed by some odd power of E, so its size must be a subset sum of the lengths of cycles of that power. Take the odd part of ord(E): every b=2^v u splits into u cycles of length 2^v, jointly. All other odd powers give coarser partitions of these pieces. The allowed sizes are therefore exactly S. Every member of S is even, giving (1).

For the oriented carrier, an orbit on an E-subset has a return orientation sign ε (product of signs when cyclically transporting its ordered vertices). On one U vertex and odd t, the factors for σ and τ are respectively (1+ε z^t)^2 and (1+z^(2t)); on even t they agree, because both sheets return without a swap. On two U vertices, the factors differ only for odd t, where they are (1+ε z^t) and (1−ε z^t). Since E has only even vertex cycles, every odd orbit of subsets has even subset size. When k is odd, only the one-vertex case can differ. After canceling common factors, the numerator at z=1 is zero if any odd orbit has ε=−1, or exceeds the denominator by a factor 2 per orbit if all ε=+1. Hence it cannot cancel whenever any relevant odd orbit exists, proving (2).

When k is even, only the two-vertex case can differ. At each odd t write p_t and q_t for positive and negative return orbit counts on E's (k−2)-subsets. The quotient is ∏_(t odd) [(1+z^t)/(1−z^t)]^(p_t−q_t). If any exponent is nonzero, the smallest such t gives a nonzero lowest coefficient of the quotient minus one; conversely zero exponents give equality. These signed imbalances are detected exactly by the signed traces of odd powers (sum over t|m of t(p_t−q_t)), by Möbius inversion on odd divisors. The trace of E^m on the (k−2)nd exterior power is the stated coefficient, because each cycle is even and contributes (1−x^length). This proves (3).

Finally d is the least positive subset-sum in S. For k=d+2 choose m equal to the odd part of ord(E). Every contributing degree-d subset of the split carrier consists of one single cycle of size d, so the degree-d exterior trace is the negative of the number of those cycles, nonzero. For k=2, the size-zero exterior trace is 1. The remaining threshold claims follow.

## Exact replay
Enumerated all all-even carriers E with total size n−2 for even n=4,...,14. Constructed actual k-subset permutation orbits and tracked return orientation sign by sorting the vertex image on each step. Tested 299 levels against the unsigned subset-sum criterion, signed odd criterion and the minimum odd/even thresholds, with zero failures.

## Archive connections
- [Dimensional tournament-as-simplex orientation](https://github.com/eliottcassidy2000/math/commit/18dcf42de4c6a479c6698e5e625b69a7af4ad34b): this is an explicit higher-dimensional reconstruction invariant, not merely viewing the tournament as a triangle.
- [March prime sorting and Platonic curvature](https://github.com/eliottcassidy2000/math/commit/b90021ba71a19266bf0c254b7121a10c96edb4ed): the abstract 3→5 threshold now occurs naturally when the hidden graph carrier shifts from valuation one to two; higher valuations give 9 and 17.
- [Arithmetic datum versus odd-cycle hypergraph gluing](https://github.com/eliottcassidy2000/math/commit/ffe7ecdc1e84a9b2a15175f643e00cde8efbd7b1): explicit signed imbalance, rather than mere gluing of local odd cycles, is what the even simplex must detect.

The theorem extends Hadamard's graded tournament idea and the previous graph/tournament collision classification into hypergraphs. A000568 global evaluation, Gilbreath and the other conjecture goals remain open.
