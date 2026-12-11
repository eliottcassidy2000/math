# Disjoint pair trades generate the even seam lattice integrally

[Ramanujan's span theorem](ramanujan_even_seam_minimal_trade_classification_and_span_20261211.md) showed that disjoint pair switches span the rational kernel and that a possible difference between their integer span and the full lattice would be dyadic. There is no such difference: the pair switches contain a **Z-basis** of the kernel at every order. The algorithm slices the seam by one port; a spare port in the smaller slice converts its lift back into a pair switch.

## The integral splitting

For a parity b in {0,1}, let E_m^b be the masks of m ports with parity b. Define L(m,k,b) as the integer histograms on that space with zero moments of all orders strictly less than k, including the count when k>0. For k=0 there are no tests, and singleton masks are a basis. A signed k-pair switch is the alternating sum of a mask and its switches along k fixed disjoint pairs. It belongs to L(m,k,b) because each monomial of degree less than k misses a pair. If k>floor(m/2), L is zero: on E_m^b a Walsh character equals its complement times the constant sign (-1)^b, so all characters are seen by the available tests.

For 1<=k<=floor(m/2), use the last port and look at its on slice. There is an exact split sequence of abelian groups

    0 -> L(m-1,k,b) -> L(m,k,b) -> L(m-1,k-1,1-b) -> 0.

The injection places its bank in the off slice. The last arrow restricts to the on slice; multiplying a moment of degree <k-1 by the last port indicator proves that its image is in the claimed lattice. Its kernel consists precisely of off-slice banks obeying the degree <k condition.

For surjectivity and for the basis, induct on m. Take a basis of the right-hand lattice formed by (k-1)-pair switches. Every one uses only 2(k-1) of the m-1 earlier ports, leaving at least one spare port j since m>=2k. Lift that switch to the on slice and add one toggle pair {j,m}. On the on slice the result is the original switch; in the off slice it is the negative of the same switch translated by flipping j. The whole lift is an integer k-pair switch. This argument uses no division, and the flip of j changes the slice parity as required. For k=1 the right-hand switches are singleton masks, so the same construction starts the induction.

The off-slice basis together with the lifts of the on-slice basis is an integer basis in the middle: restrict and subtract the on-slice expansion first, then expand what remains in the off-slice basis. Linear independence follows from the same restriction, so this is a split sequence over Z, not just Q. At m=2k the off-slice left term vanishes, and the basis consists entirely of the lifts; one spare port is still available. The proof works for odd masks too.

## Exact size and replay

For k>=1 (and k<=floor(m/2)), the number of basis elements is

    2^(m-1) - sum_(j=0)^(k-1) binom(m,j),

the number of hidden characters. The recursive counts from the two slices give the same answer. For example the deepest even seven-port kernel has basis size 35, despite the 840 individual minimum switches. A replay generated the recursive bases for m=2 through 10, both parities, all nonzero orders: 6,796 basis elements and 355,916 exact zero-moment checks, also verifying the rank identity at each order. Choose the lowest available spare port in every lift to make the basis deterministic.

Consequently any two same-reading banks differ by an integer combination of the smallest disjoint-pair switches, even when their specific difference was originally described using larger even toggle blocks. This is a lattice statement, not a claim that every step of the basis expansion stays nonnegative. A Markov basis for the nonnegative fibers would need that additional path property.
