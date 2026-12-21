# The 109-prime fence's three-for-two floor stays six under full free rephasing

Combine [Hardy's fixed-phase three-for-two census](hardy-gilbreath-row238-109-bank-three-for-two-boundary.md) and [Lagrange's simultaneous free rephase](lagrange-gilbreath-row238-109-bank-arbitrary-free-rephase-two-for-one.md). On [Shannon's 109-prime bank](shannon-gilbreath-row238-109-prime-three-for-two.md), **all 209,934 three-row deletions still leave at least six holes after two replacement primes and any simultaneous phases at 61, 71, 809**. The four other old guards cover only four. This includes repurposing a deleted prime and arbitrarily large singleton replacements. The bound is local to this bank and does not raise the global cardinality lower bound.

Six is attained with original free phases: delete (47,35), (229,114), (293,151), and add back (47,35), (229,114). The residual offsets are 1822, 2202, 2650, 2788, 3546, 3666. Thus the sixth hole is not a rounding artifact.

**How to reproduce the finite exclusion.** Reuse Q,U,F,base,flex from Shannon's note. For each u∈U retain the set of paid row indices whose class contains it, not counting the three rephasable old primes. After deleting a triple collect exactly the holes whose retained index sets are subsets of that triple. In the exact replay these exposed lists split into 155,326 lists of size at most 31 and 54,608 larger lists, with maximum size 77. The three free phases all have at least one nonempty legal restriction (even before deleting paid rows). An empty class can therefore be dropped from their candidate lists by domination.

For each exposed list H form binary coverage masks. First make the free mask lists by each residue modulo 61, 71, 809, excluding residues of Q. Then make the paid lists by factoring all differences between distinct exposed holes: a multi-hole replacement must divide one of those differences. Disallow undeleted paid names and all old names; allow deleted names. Group all eligible pairs by the same (p,residue). Add two independently fresh singleton options: distinct primes greater than the whole interval can hit any chosen one hole each without touching Q. Enumerate one mask from each free list, and two paid masks on distinct primes. Use the following equivalent stopping rule (singleton count is added after taking the union):
```text
for each deleted triple:
    H = exposed list
    for each free mask triple:
        M = bitwise OR of its masks
        for each distinct-prime paid mask pair:
            U = M OR paid mask 1 OR paid mask 2
            assert popcount(U) + number of fresh singleton options < |H| - 5
```
The two singleton options have empty masks typed as two distinct fresh prime names. Capping the left side by |H| is optional. Sort paid masks by decreasing size and skip a whole block if the sum of maximum possible contributions is already below |H|−5; this does not change the test. With that pruning the replay finds zero counterexamples in either size range. Directly checking the six-hole witness gives equality. This certificate concerns interloper coverage only, not the primality of the marked sites.
