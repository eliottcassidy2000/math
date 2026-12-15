# Sharp exponential cost of an endpoint sweep for Gilbreath folds

[Fermat's one-site sieve](https://github.com/eliottcassidy2000/math/commit/fe1a18e7f2365f7a625ce344790b68c8fe5e29e9) bounds each depth-D cell by 4^D affine pieces in one marked prime position. For a whole same-row comparison menu, one can instead choose an outside prime position and use **at most 2^D pieces**. The endpoint upper bound also appears independently in [Lagrange's same-row sieve](https://github.com/eliottcassidy2000/math/commit/57d67e95a184de2238725c2a5723f09770bb82b6). The new point is that the base is sharp for real positive tapes, even for an adjacent strictness test on its nonflat pieces.

## The endpoint upper bound

A cell at row h and position i depends on prime positions i,…,i+h+1. At either endpoint only one child is ever affected when that prime position is varied. The other child is constant. Starting from the affine gap, each fold is a map A↦|A−c| on the varying function, so there are at most 2^h affine pieces and the slope on any open piece is +1 or −1 in full-gap prime coordinates.

Fix one row h. Expand a signed test comparing two absolute distances as a sum of row-h cells, collecting repeated roots and discarding canceled ones. Take the rightmost prime position of the surviving roots. The rightmost surviving root is unique, and no other root depends on that prime. The test therefore has at most 2^h pieces with nonzero slope; that slope is an integer of magnitude 1 or 2. This choice never uses the left block-start prime as the free variable. The same applies to a signed difference between adjacent cell values. The noncongruence slab count is O((T+1)2^h), and for an odd modulus q (prime or composite) the slope is invertible, so the congruence slab count is O((T+1)(Y/q+2^h)) on an interval of length Y. These replace 4^h only for the applicable tests. In a cross-row test several roots can share each extreme prime, and if they cancel slopes at both extremes the argument does not substitute for the general one-site sweep.

## An exact tent tape

Let h≥1, M a positive integer, and vary the initial leftmost gap x in [0,2^h M]. Fix the next h gaps by
```
g_(1+i) = Σ_(j=0)^i binom(i,j) · 2^(h−j−1) · M,   i=0,…,h−1.
```
All their forward differences on the fixed subtriangle are positive, and its first-column entries in rows j=0,…,h−1 are c_j=2^(h−j−1)M. This follows immediately by taking successive forward differences of the Newton basis binom(i,j). Therefore the full variable left-column recurrence is f₀=x and f_(j+1)=|f_j−c_j|.

After j steps there are 2^j consecutive affine pieces of equal length 2^(h−j)M, with slopes alternating in sign and full range [0,2^(h−j)M] on each. The next c_j bisects that range, so each piece splits in two. In particular the h-th cell has exactly 2^h pieces and is the distance to the odd multiples of M on the whole interval. The signed strictness test f_(h−1)−M has 2^(h−1) separate near-zero slabs, one around each odd multiple, with absolute slope one. For an integer T<M the strict solutions 0<|f_(h−1)−M|≤T contribute exactly 2^h T integer choices of x. Earlier left-column zeros lie at multiples of 2M, so restricting to these choices does not introduce any earlier zero in the triangle. This certifies an exponential lower bound even for the active-branch counting used by the sieve.

This is an extremal count for positive **real/integer gap tapes**, not a prime-tuple theorem. It is compatible with the [actual-prime growing-depth proof](https://github.com/eliottcassidy2000/math/commit/ea5d3b9c7d86b37cb1d3c2b12fa1cb766d5f3408), the [local shared-cone count](https://github.com/eliottcassidy2000/math/commit/ac013bd99cf2b97662774d13c62e032e1d0b62cb), and the [row-zero width barrier](https://github.com/eliottcassidy2000/math/commit/8566c337690ea5ea869bdf0d1a3cdda87c118531). It sharpens one exponential constant, not the leading D log H term or the prime-2 wall. The corresponding source is [the marked one-site atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/f263bae5ef2bc09e982a61c9c2174fb1d7e47518): only the ancestry of the chosen mark can bend the slice.

[Replay of 16,378 integer evaluations](../04-computation/gilbreath_endpoint_piece_count_sharp_exponential_tent_20261215.js).
