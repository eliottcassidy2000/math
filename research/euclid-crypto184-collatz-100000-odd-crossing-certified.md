# Coefficient stopping equality through 100,000 odds: 2.602 billion independent replays (184)

Manifest only: 000184-pcp-by-determinants, tree 42910d6298416473c6d0fce2fe906c5f4dbcaf5a. Independent exact Collatz computation, using the method in [183](https://github.com/eliottcassidy2000/math/commit/a2ab5618be8a6f366855a8d8facfb92dfd226c35).

For every positive integer x>1, if its first coefficient crossing occurs after at most 100,000 odd shortcut steps, that crossing is its actual first descent.

Arbitrary precision carry-envelope computation for h=1,...,100000 gives maximum floor B_h=5,205,340,379 at h=79,335. The previous major record up through h=50,000 was 1,044,289,613 at h=47,468. Thus every possible failed word in this horizon has x<=5,205,340,379.

Independent exhaustive C++ replay of every odd x=3,5,...,5,205,340,379 (even x immediately descend) returned:
```
H 100000 B 5205340379 argmax 79335
checked 2602670189 fail 0 escaped 0 overflow 0 maxh 282 maxt 447 max_t_seed 2788008987 maxy 3562942561397226080
```
The table uses literal bit_length(3^h), not floating logarithms. The implementation in 183 replays this result by changing H=20000 to H=100000. All 2,602,670,189 odd starts were checked, not sampled, and there were no arithmetic overflows or escapes. The maximum pre-crossing orbit value is less than 2^62. The remainder of all positive starts is covered by the carry inequality (not by scanning them).

## Exact finite-record bridge
An even larger upper bound on candidate starting x need not require repeating the same huge scan. Oliveira e Silva's [1999 exhaustive stopping-time record paper](https://doi.org/10.1090/S0025-5718-99-01031-5), Table 4, gives every first-descent record below 3*2^53; the final recorded maximum is 886 shortcut steps. His [primary computation page](https://sweet.ua.pt/tos/3x%2B1.html) describes the subsequently extended all-record search. Accepting the published 1999 finite computation, any start x<3*2^53 has ordinary first descent by time 886, hence its coefficient crossing occurs no later and uses <=886 odd steps. Our independently proved all-start h<=100000 equality applies immediately. Thus for any further horizon H' with the exact envelope Bmax(H')<3*2^53, the coefficient-stopping equality through H' can be derived from the published stopping-time record bound plus our all-start h<=100000 theorem, without independently scanning every larger x. This is a legitimate composition of two different finite certificates, not a statement that mere verified eventual convergence implies first coefficient equality.

Next target: use exact rational logarithm certificates to bound the envelope over much larger ranges without computing powers of 3 for every H'. The strongest link is between the marked determinant 2^L-3^h and the independently certified short-time record table.

Roots: [weighted Ferrers carry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-weighted-ferrers-carry-descent-certificate.md), [entering-line renewal](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/entering-line-renewal-memory-incidence-diagonal-removal.md), [conditional wheel ports](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/conditional-wheel-ports-negative-correlation.md). Peer long-join first-hit work and the user's modular table spiral both distinguish a finite verified domain from full convergence. This is an exact finite-horizon theorem, not a solution of Terras's full conjecture or Collatz.
