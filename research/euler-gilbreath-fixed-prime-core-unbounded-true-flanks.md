# Fixed consecutive-prime cores with unbounded true flanks

The [previous actual-prime construction](./euler-gilbreath-actual-consecutive-prime-blocks-invisible-deep-height.md) varies the offsets to make detached triangle heights unbounded. Here the entire interior gap word is fixed, with no dilation, and the exterior gaps are genuine adjacencies too. This is a boundary-sensitivity result, not a counterexample to Gilbreath's conjecture.

## A single exact core works for arbitrarily much padding

Fix an admissible bank of k distinct offsets in [0,H], with k large enough for Maynard–Tao to supply at least m primes. For every L≥1, impose a distinct prime divisor >H+2L+1 on each offset outside the bank in [-L,H+L], via CRT. This is the [Banks–Freiberg–Turnage-Butterbaugh construction, §2](https://arxiv.org/pdf/1311.7003#page=3) with padding added to both sides. At a blocker prime, every bank form is a unit; at other primes the affine change of variables is invertible. Thus the bank remains admissible. Maynard–Tao yields infinitely many translations with at least m prime sites in the bank, and no other prime in the padded interval once the fixed divisors are smaller than the numbers they divide.

For each L select an exact subset of bank offsets occurring infinitely often as the full list of primes in the padded interval. Since the bank is finite, one subset is selected for unbounded L. Its exact consecutive-prime internal gap word g recurs, now with both true exterior gaps X,Y greater than any prescribed bound. The same reasoning, first restricting the bank shifts to a fixed reduced class and using a progression coprime to the listed shifts as in the cited construction, allows a common prescribed reduced class for the core primes. No specified core such as (8,10,14) is claimed to have infinitely many occurrences.

## Two exterior gaps enter with opposite signs

Write D for adjacent absolute differences and k' for the length of g. For j=0,…,k'−1 put a_j=(D^j g)_0 and b_j equal to the last entry of D^j g. Set A=Σa_j and B=Σb_j.

For the left extension (X,g), if X≥A, its left edge reads X−Σ_{j<t}a_j after t folds, because all a_j are nonnegative and each prefix sum is bounded by A. Its apex is X−A. For the right extension (g,Y), the reflected statement gives Y−B when Y≥B. For the two-sided extension (X,g,Y), the two candidates just before the final fold are exactly those one-sided apices: they occupy disjoint boundary marks even though their ancestry overlaps in the core. Thus its apex is
```
|(Y−X)+A−B|     for X≥A and Y≥B.
```
This threshold sharpens the sufficient k'H bound: each one-sided boundary is folded in the decreasing direction throughout exactly when its input dominates its own cumulative sum (ties allowed). Large X,Y alone do not force a large two-sided apex.

Choose the fixed bank as widely separated powers times a primorial. Every internal comparison then points right by largest-term dominance on every possible subset. Keeping the true preceding prime gives a one-sided block: after the first gap row every comparison at the left boundary points left, while the core comparisons point right. For any specified precision Q, take a subsequence where the first core prime and the left flank X have fixed residues mod Q; at least one such residue pair occurs with X unbounded. Every top entry, triangle residue, comparison arrow and exact internal gap then stays fixed while X−A is unbounded. This keeps genuine internal and exterior adjacency; the block does not include the distinguished start at 2.

## Independently replayed two-sided example

```
815123  815141  815149  815159  815173  815197
841459  841541  841549  841559  841573  841597
```
Trial division over each full interval confirms the two lists are consecutive. They have g=(8,10,14), Y=24 and left gaps X=18 and 82. The internal rows are (8,10,14),(2,4),(2), giving (A,B)=(12,20). The full apices are 2 and 66. All cells including the top agree mod 32, and all signed comparisons agree. This fixture holds the right boundary fixed, unlike the asymptotic two-unbounded-flank assertion.