# An exact 2^n family of safe cap-three rows with a single boundary rise

The [all-depth alternating-fold theorem](https://github.com/eliottcassidy2000/math/blob/aa11f4704c02cfbfbe7ed6324f2e22e0315b9097/research/gilbreath-cap-three-alternating-layers-fibonacci-to-ten-step.md) uses an odd Pascal row after a chosen fold. Here impose a different condition, directly on the **left boundary**, not on every entry in a later fold.

A length-n cap-three word has a nondecreasing safe left boundary if its successive left apices are all zero or have the shape 0^L 1^(n−L) for some 0≤L<n. **Exactly 2^n words have such a boundary.** The all-zero word is the only one with all-zero boundary. For each L<n there are exactly 2^(n−L−1) words, with an explicit binary encoding. In particular exactly 2^(n−1) words have left boundary identically one.

## Exact decoder

Fix L<n. The first L symbols must be zero: until the first nonzero letter, all preceding letters are zero, and the left apex at that position equals the letter itself. The same argument forces a_L=1. Thus the first interior letter has occurred. For all later prefixes, an apex of 3 is impossible by the extreme-window lemma: a capped window folding to 3 must consist entirely of 0 and 3. Therefore every later apex is exactly 1 iff it is odd.

Write x_i=a_i mod 2. Pascal parity gives the left-apex parity at depth j as Σ_(i≤j) binom(j,i)x_i. Over F₂ the Pascal transform is its own inverse: composing with itself, the coefficient from i to j is binom(j,i)2^(j−i) modulo two. So the unique required parity tape is
```
x_i = 0                                        for i<L,
x_i = Σ_(j=L)^i binom(i,j) mod 2               for i≥L.
```
It has x_L=1. At each i>L either of the two digits with parity x_i is permitted: mark membership in {0,3} chooses one, with the other in {1,2}. The first interior letter remains inside every tested prefix. This is why **no bound on later runs of marks is needed**, in contrast with a later-fold certificate, whose moving windows can forget the first interior letter. These choices give the claimed bijection, and summing the geometric series plus the all-zero word gives 2^n.

For L=0 the parity tape is 1,0,0,…, so the identically-one boundary is exactly the family starting with 1 and having all later symbols in {0,2}. For L=1 the tape after the leading zero is all ones: the word starts 0,1 and may then use 1 or 3 independently. The same per-prefix argument applies to infinite words, with no claim that an actual prime-gap row belongs to the family.
