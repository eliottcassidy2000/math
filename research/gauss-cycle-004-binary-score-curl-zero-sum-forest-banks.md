# Binary tournament score/curl repair: a zero-sum forest threshold

Cycle 19/223, 000004 (implementation topic excluded). Extends the archived [unit-tournament rotation theorem](https://github.com/eliottcassidy2000/math/blob/main/research/runner-m3c-simplex-integral-lift-and-modular-rotation-fibers.md) and [ternary fiber classification](https://github.com/eliottcassidy2000/math/commit/451ebdc57e6c608f39483f0f4f6e96969d2b312d), rather than duplicating them. The read variables here are skew 0/1 orientation coordinates (equivalently actual +/-1 signs at twice the stated modulus), so differences are 0,+/-1. Read scores and rooted triangle curls mod m>=2. Additional queries are named actual arcs.

## Exact universal fixed-bank optimum
If m does not divide n, zero extra reads suffice. If m|n the optimum is:
m=2 or 3: n-2;
m>=4: n-m.

For m>=4 every optimal bank is a forest with m components whose sizes are all congruent to the SAME generator of Z/m.

Proof: two tournaments with identical base receipts differ by a gradient on vertex potentials mod m, with sum zero after anchoring and n times each potential zero. Pair differences must belong to {0,1,-1}; if nonconstant, a unit occurs, hence m|n. When m>=4 at most two potential values can occur, adjacent on the cycle, so the alias is a uniform dominance-cut reversal, with both shores divisible by m. Marked edges preserve it iff they avoid the cut. For m=2 the same cut-size requirement applies, but arcs need not be uniform. For m=3 a three-shore reversal additionally occurs when all three sizes are congruent mod 3, exactly as in the archived classification.

For m>=4 a marked graph with component sizes s_i works universally iff no proper nonempty subcollection sums to zero mod m. Necessity is witnessed by a tournament orienting the corresponding two shores uniformly; sufficiency follows from the alias description. Thus the s_i form a minimal zero-sum sequence modulo m. In any ordering of c terms, its c prefix sums before the last sum are distinct, so c<=m. Equality forces all terms equal: compare consecutive adjacent swaps in the ordering, which change only one prefix sum; when c=m both lists exhaust all residues, so that changed sum is actually the same. The common term must have order m. Therefore at least n-m edges are required. Achieve equality with m-1 singletons and one tree on n-m+1 vertices; all sizes are 1 mod m. The exact optimal structure follows. Its count is
 n!/m! * sum_{a unit mod m} sum_{s_1+...+s_m=n, s_i>=1, s_i≡a mod m} product [s_i^(s_i-2)/s_i!].
At a singleton its factor is 1. Eg n=8,m=4: one 5-vertex tree and 3 singles, giving C(8,5)*5^3=7000 optimal banks.

For m=2 the minimal zero-sum sequence has length <=2, and a singleton+tree works, hence n-2. For m=3 any zero-sum-free proper subcollection requires c<=3; c=3 forces all sizes equal mod 3, exactly the three-shore alternative (orient those components cyclically). Thus c<=2 is necessary, singleton+tree sufficient, again n-2.

## Known fiber versus fixed universal bank
For m>=4 and m|n, a particular base fiber consists of k permitted rotations of its cyclically ordered strong components. k=1 requires no further reads. For k>=2, a comparison between distinct components is a binary membership test on a cyclic interval of the k candidate cuts. Every such cyclic interval can be realized by a pair of component arcs with endpoint components between the boundary cuts. Hence optimal adaptive reads are ceil(log2 k), by interval bisection and binary decision-tree bound. Optimal nonadaptive reads within that known fiber are ceil(k/2): each interval changes its bit at at most two boundaries, and to distinguish all k consecutive candidates each boundary must see a change. For even k=2h, choose h intervals switching the h bits on in order and then off in the same order, giving 2h distinct words; for odd k delete one candidate from a (k+1)-cycle construction and restrict the intervals. Worst fiber size n/m attained by transitive tournaments. Strong m=3 double fibers need just one comparison across their unique marked shores.

Thus unrestricted ring-valued chart repair (n-2 universally) and true tournament repair (n-m at m>=4) separate sharply even before accounting for adaptation. No implementation/security claim.

## Archive joins
- [July switching parity class](https://github.com/eliottcassidy2000/math/commit/22a781f67bf0cd3e98b70a77ba9171978e86cbf2): the parity class survives only certain switch cuts; our general modulus constrains the component-size sums.
- [July invariants and Seidel switching](https://github.com/eliottcassidy2000/math/commit/0547dcce6f981ebb15b8449e688113387fca7246): distinguishing the allowable orbit moves from the full ring-valued kernel is precisely what changes the budget.
- [November block-12 prefix residues](https://github.com/eliottcassidy2000/math/commit/d2bab54307fa68b3e419ce7005be46aec6798dbc): distinct prefix receipts saturate a cyclic group; here maximal saturation makes all increments equal.
- Peer exterior Catalan rank staircase: hidden rank versus actual representable states is the decisive distinction, with our sharp 3->4 transition.
