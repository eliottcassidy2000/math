# Opposed parity rails close the one-erasure puncture budget

The [puncture decision problem](absolute-shtuka-puncture-adaptive-erasure-all-budgets.md) has a good report (all passes), while every bad report's passing labels are contained in one prime residue class. Each full residue-class report is realizable by the integer witness in the gcd criterion. Each label is available once. Let L≥1 count wrong answers and E count visible erasures.

**Theorem.** On 0,…,n−1 with n≥2(2L+E+1)+4, the adaptive budget satisfies
```
3L+E+2 ≤ A(E,L) ≤ max(3L+E+2, 3L+ceil(3(E+1)/2)).
```
In particular A(1,L)=3L+3 for every L≥1 (with n≥4L+8). This eliminates the last one-read gap for one erasure and improves the previous general upper bound by one for every positive odd E.

## Proof

Set B=2L+E+1. Use the B even labels starting at 0 with step +2. Start the odd rail at the unique value congruent to 1 mod 3 among 2B−1, 2B+1, 2B+3, and take B labels with step −2. The board condition fits both rails.

For these two rails the residues modulo 3 repeat in orders (0,2,1) and (1,2,0). If A and C reads have been taken, each residue has floor(A/3)+floor(C/3) guaranteed occurrences; the extra residues are a prefix and suffix of opposite ends of the same three-element order. Thus every class holds at most ceil((A+C)/3). For p≥5 the arithmetic progressions give a bound of ceil(A/p)+ceil(C/p)≤floor((A+C+2p−2)/p)≤ceil((A+C)/3) for A+C≥4. The last inequality follows from the p=5 bound and checking 4≤A+C≤11, after which 2+(A+C−2)/5≤(A+C)/3.

Take on each rail until L+1 passes have been seen on that rail. Reject immediately if total failures exceed L. The two parity rivals are both dead once each rail has L+1 passes. On any transcript with at most L failures and E erasures, this takes at most 3L+E+2 reads and no rail exceeds B reads. If necessary pad, respecting both rail orders and capacities, to
```
N = max(3L+E+2, 3L+ceil(3(E+1)/2)).
```
There is enough capacity since N≤2B. If there are at most L failures, there are at least N−E−L passes. Against any odd-prime class at least N−E−L−ceil(N/3) of these passes are incompatible, and this is ≥L+1 by the choice of N. The usual parity adversary after E up-front erasures gives the stated lower bound; see the preceding note. A class with fewer genuine passes cannot rescue a bad report because the proof uses only observed passes outside that class.

## Scope
The proven uniform board condition above is n≥2B+4. The rail reversal prices the local puncture bank; it does not supply a global shtuka. Its structural analogue is the distinction between [one erased square-sum edge](first-25-square-sum-path-one-erasure-bank.md) and a wrong one: erasures spend physical positions, whereas lies spend disagreement margins. Here the complementary ternary prefixes make the parity decision procedure automatically control every odd-prime obstruction at the exact one-erasure budget.
