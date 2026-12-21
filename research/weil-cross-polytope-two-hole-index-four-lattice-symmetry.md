# Two marked checkerboard holes give an index-four lattice and a wreath stabilizer

Extend the [6D single-hole lattice](https://github.com/eliottcassidy2000/math/blob/c019b16ab79fa3a95f5c2604bdc35104e24fede1/research/hadamard-cross-polytope-parity-cover-next-dimension.md) and its [five-rung metric-stabilizer tower](https://github.com/eliottcassidy2000/math/blob/7fec23374074c4a13aab364930e64396e172b926/research/hadamard-cross-polytope-deep-hole-five-rung-tower.md). Keep ordinary ℓ₁ norm and the lattice origin. Two deep-hole classes can generate a second additive extension already at n=8: it has **144 shortest vectors**, and its metric stabilizer is **(S₄×C₂) wr C₂**. This is a lattice construction, not an upper bound on the translative kissing number and not a claim about the ordinary tower of this wreath product.

## The lattice and its contacts

Let n≥8 be even, (D_n={z\in\mathbb Z^n:\sum z_i\equiv0\pmod2}), (q=(1/2)^n), (L=D_n+\langle q\rangle), and (h=e_1+q/2). Choose a set A of even size k with 4≤k≤n−4, and write (a=-\mathbf1_A/2). The two holes are h and h+a. The union of their two cosets with L is not additive: the fourth coset must be (a+L). The lattice is
```
M = L ∪ (h+L) ∪ (h+a+L) ∪ (a+L).
```
Indeed (2h,2a\in L), and the four classes are distinct (h is not half-integral, a is half-integral with a proper residue support). The hole cosets have ℓ₁ minimum (n/4+1/2>2) by the parity rounding formula. The half-integral coset (a+L) has minimum (min(k,n-k)/2\ge2), because its half-coordinate supports are A and its complement. In each support, exactly half of the choices of nearest-coordinate signs have the required checkerboard parity; there are no other vectors at that minimum. Finally, L's own shortest count is (2n+4\binom n2=2n^2); its all-half-coordinate coset has norm at least (n/2).

The shortest-vector count of M is therefore
```
2n² + 8·1[k=4] + 8·1[n−k=4].
```
At n=8, k=4 both indicators contribute, giving 144. At n=10, k=4 only one does, giving 208. These counts include all signs and count distinct vectors.

## Which signed permutations survive?

A linear ℓ₁ isometry is a signed permutation. Its integer lattice is D_n, and the four half-grid residues modulo the integer grid have supports ∅, A, Aᶜ, and [n]. Thus its underlying permutation must preserve or exchange the two shores. The signs preserving the quarter-grid h-coset can change only one of those same four sets: the difference of a signed image of h from h has half-grid support exactly the changed signs. Conversely every one of those four sign changes is admissible. Flipping either shore has even parity, and the integer changes required to rewrite (-\mathbf1_{A^c}/2) as (q+a) have even sum. Permuting coordinates preserves the h class up to its e₁ term, which only changes by an element of D_n. Hence the center-marked metric stabilizer is
* ((S_k\times S_{n-k})\times C_2^2) for unequal shores;
* ((S_k\times C_2)\wr C_2) when n=2k, with outer exchange swapping both permutation factors and the two independent sign bits.

The all-axis contact shell supplies the two coordinate sets, while the extra contacts keep the matching of sign flips to shores. This is the same distinction between marked data and a group order as in the [Petersen folded two-graph](https://github.com/eliottcassidy2000/math/blob/e6256fc868aeb60776a0b7850d3f8693552242d9/research/weil-petersen-slab-sharp-tournament-tiling-symmetry.md). It is not the same as a [Hadamard readout](https://github.com/eliottcassidy2000/math/blob/672069b22219e7923558d9c1898303fc07aef0de/research/shannon-cross-polytope-40-contact-square-incidence-hamming.md): that construction used named face incidences, not this metric subgroup.
