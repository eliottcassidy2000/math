# Swapped Collatz hops can share the exact endpoint, but not the middle table

An odd-to-odd hop on sign ε sends x to (3x+ε)/2^a, where a≥1 is the exact valuation. Fix distinct a,b≥1. Compare genuine paths with successive hop lengths (a,b) and (b,a), allowing their positive odd starts to differ. **They can end at the same integer if and only if a≡b mod 6.** When they can, all sufficiently large positive odd endpoints in one class mod 18 work. The joint endpoint is completely uninformative about the swap, even with its whole multiplication table.

This complements the [named same-input affine comparison](https://github.com/eliottcassidy2000/math/blob/93b64da8254a2b871ff62f431cdef7c095d3fd18/research/collatz-adjacent-hop-swap-sharp-ternary-depth.md). In that comparison a common formal input is held fixed, so the endpoint change is visible at a sufficiently deep ternary read. Here the actual positive seeds differ, and the exact endpoints can be identical.

## Invert the two hops

For a proposed odd endpoint z, the (a,b) history requires middle vertex y=(2^b z−ε)/3 and initial vertex x=(2^(a+b)z−ε(2^a+3))/9. Swapping a and b exchanges those formulas. Both starts are integral exactly when
```
2^(a+b) z ≡ ε(2^a+3) ≡ ε(2^b+3) (mod 9).
```
The second congruence is equivalent to a≡b mod 6, by the order of 2 mod 9. Then z lies in one mod-9 class, and there is a unique odd lift mod 18. The middle values are also integral, as follows either by reducing mod 3 or from 3x+ε=2^a y and coprimality. Every displayed integral predecessor is odd, since its numerator and denominator are odd. Choosing z sufficiently large makes all heights positive. These identities and odd intermediate values certify the valuations are exact, not just allowable multiples. The absolute start gap is |2^b−2^a|/9, independent of z. The middle vertices differ by |2^b−2^a|z/3, so the two middle table sizes differ.

## A sharp literal read at the interior staircase

Put the table of size 4y+ε on the outgoing arc from each odd vertex, and let m be the smaller of the two possible middle table sizes. In the common row/column coordinate system starting at zero, the lower-left corner with side ceil(sqrt m) agrees completely, by the [literal overlap bound](https://github.com/eliottcassidy2000/math/blob/c6c07a2f47c4d30c73248c000913a622543ff721/research/collatz-two-table-rails-coprime-arrow-seams.md). Allow just one more row and column and set u=ceil(sqrt m); then the one cell (u,ceil(m/u)) distinguishes the histories. Its product is at least m and below 2m, hence below the lcm of the distinct moduli. That makes equal least residues impossible. Here m≥3 and the requested cell fits both tables. No number of reads in the smaller agreed corner could distinguish the candidates. This sharp statement concerns a supplied pair and a named interior checkpoint, not an unmarked photo of a complete trajectory.

For (a,b)=(1,7) on the plus rail, 483→725→17 and 469→11→17 have equal endpoint and respective middle orders 2901 and 45. The corner through coordinate 6 is identical. At coordinate (7,7) the residues are 49 and 4. On the minus rail, 541→811→19 and 555→13→19 are a second check. These are finite coalescing trajectories, not an escape example.
