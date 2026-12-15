# Five-sheet orientation has a genuine index-three hole

The [four-sheet deck model](https://github.com/eliottcassidy2000/math/blob/c82e1c171b3393eee0c10f61dc831f3a0fab61cc/research/determinant-cover-deck-orientation-interval-and-tetrahedron.md) has an index-two parity tetrahedron. At five sheets a different defect is possible. This is a Boolean orientation model, not a fifth coordinate sheet of the sextic.

Use the five relative four-bit words consisting of zero and the four weight-three words (v_i=1-e_i), with capacity one each. Request that two rows be flipped and that the four relative marginals of the flipped rows each be one. These are actual aggregate sheet totals: the unflipped relative counts are (3,3,3,3), so the desired sheet totals are (2,3,3,3,3) under the source's deck convention. All four per-sheet parity prechecks pass.

The four nonzero words form the columns of J−I. If y is the desired relative marginal vector and S=sum y, the solved values are
```
t_i = S/3 − y_i   (i=1,…,4),   t_0 = s0 − S/3.
```
Thus the named support has exactly one extra lattice check: S=0 mod 3. In the example S=4 and the unique fractional solution has t_0=2/3 and each t_i=1/3, strictly within the box. No integral solution exists. Tripling capacities and the requested sheet totals clears the obstruction, giving t_0=2 and each t_i=1.

## Exact repair against additional named words

For the *same orientation right-hand side* (flip two rows with marginal vector 1111), a fractional solution is already present. An integral solution chooses two complementary four-bit labels, since each coordinate must occur once. Adding any one weight-one word allows its already available weight-three complement. Adding 1111 allows 0000. But adding a single weight-two word does **not** repair it, even though the enlarged column lattice is then the full integer lattice: that word has relative weight 2, which generates the old quotient Z/3. For a bank of new weight-two words, repair happens exactly when it contains a complementary pair. This is a capacity/positivity obstruction *inside the enlarged lattice*, as distinct from the original index-three obstruction. The fixed-right-hand-side comparison concerns orientation margins; changing the word bank changes how those margins translate back to aggregate sheet totals, not the orientation equations.

This gives a precise stopping point for a naive generalization of the four-sheet repair: killing the lattice quotient by adding one available word need not yield an integer point inside the positive box. The same distinction explains why the golden-norm Ferrers cube, whose named choices are independent, should not be identified with the deck-orientation projection.

## The whole family

With b≥3 relative bits, use 0 and the b columns of J−I. The same inverse replaces 3 by b−1, so the index is b−1. The two-flip, all-ones marginal target has fractional coordinates (b−2)/(b−1) at zero and 1/(b−1) at each of the b other words. A single added middle-weight word of weight w in [2,b−2] eliminates the lattice obstruction exactly when gcd(w,b−1)=1, but never creates the missing complementary pair. Whenever b≥4 is even, weight two gives such an example; for odd b≥5, test the same coprimality condition rather than assuming it.
