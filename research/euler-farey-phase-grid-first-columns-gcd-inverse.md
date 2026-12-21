# The first three canonical Farey phase columns are explicit

In the [chamber-invariant phase grid](paley-farey-phase-grid-chamber-conjugacy-and-totient-count.md), let n=m+1, let A rotate all n sites, and B rotate 0,…,n−2 while fixing n−1. Count connected choices of a in Z/n for B^b A^a. For n≥4 the exact column counts at b=0,1,2 are
```
b=0:  φ(n)
b=1:  [2 divides n] φ(n/2)
b=2:  φ(n)/2 + [3 divides n] φ(n/3).
```
In the last formula the bracketed term is omitted when its divisibility fails. The same counts hold in the opposite columns −b mod m: replacing both phases by their negatives gives a permutation conjugate to the inverse. These formulas are slices of the proposed full totient identity, not its proof.

At b=0 the permutation is a rotation. At b=1, B A^a=(0 n−1) A^(a+1). Write g=gcd(n,a+1). If g=1 the two marked sites lie on one rotation cycle, which the transposition splits. If g>1 they are in different residue cycles and the transposition joins them, leaving g−1 cycles. So success is precisely g=2, giving the second formula.

At b=2, B² A^a=(0 1 n−1) A^(a+2). Set g=gcd(n,a+2). If g≥3 the three marks meet distinct residues, so the splice joins those three cycles and leaves the others untouched: success iff g=3. If g=2 the 3-cycle is even, so the parity of the number of components remains even. It cannot be connected. If g=1, cut the rotation at {0,1,n−1}. The cyclic positions of the two nonzero marks are u and n−u with u=(a+2)^(-1) mod n. Relative to zero, the marked order agrees with the splicing cycle iff u<n/2. A matching order gives a three-cycle on the marks, while the reverse order gives the identity. Exactly half of the units of Z/n satisfy u<n/2, by the involution u↔n−u. This proves the third formula.

For the inverse-column symmetry, B^(−b) A^(−a) is conjugate to A^(−a) B^(−b), which is exactly (B^b A^a)^(-1). The precomposition order matters for the marked return but does not change this abstract cycle type.
