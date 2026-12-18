# The carry Hall bound is exact in every finite digit quotient

In the [Hall carry bound](./square-sum-carry-free-hall-defect-25-32.md) two binary source classes (4 and 25 mod 32) must compete for the same class 0. In fact this is the whole matching deficit at *every* binary depth k≥5 and every set of positive digit depths at finitely many odd prime bases. The construction uses complements in the named higher digit register, not independent matches chosen one row at a time.

Use a bipartite graph of residues modulo M=2^k∏p^h, and allow x→y iff the low k/h digits add without carry in the respective bases and x+y is a square modulo M. Loops between two copies of a residue are allowed. All nonisolated vertices have density 9d/32, where d=∏(R_p+1)/p and R_p is the maximum square digit. The prior Hall defect bounds the maximum matching by dM/4. To attain it drop binary class 25 and pair the other eight low classes by the involution

    0↔4, 1↔24, 8↔17, 9↔16.

Above bit 4 complement every bit. Thus the entire binary sum is 2^k−32+4 or 2^k−32+25. The first is 4 times an odd unit congruent to 1 mod 8 (if k=5, it is 4), and the second is 1 mod 8. Both are squares mod 2^k. At odd p, send the least digit j to R_p−j; complement all higher digits with respect to p−1. The sum is R_p+p^h−p, a nonzero square mod p, hence a square mod p^h by simple-root lifting. Pair the target residues with CRT. This is an involutive bijection on precisely dM/4 source classes, attaining the Hall bound.

The result closes this particular quotient relaxation: no amount of extra finite digits can improve the bound by a matching estimate on these unrestricted residue classes alone. It does not give a matching on [1,n], because the matched residues only guarantee a square congruence, not an integer square between the chosen representatives. Nor does a matching impose connectivity or path order.
