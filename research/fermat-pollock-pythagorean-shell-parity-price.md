# Pythagorean shell moves and their exact Pollock parity price

19 December 2026. Follow-up to the [solid parity dictionary](https://github.com/eliottcassidy2000/math/blob/a22ffcddeb590264a94224df822f3f070b1b88c5/research/fermat-cubic-parity-petersen-metagraph-cut-cycle.md) and the [fixed-rotation density obstruction](https://github.com/eliottcassidy2000/math/blob/f3df1ec0d5e572e2ab2a7fa77bf67184a729d08e/research/fermat-pollock-solid-rotation-fixed-locus-density-obstruction.md). Rather than repeat slots that a rotation fixes, let a Pythagorean rotation move the slots and keep track of what the cubic actually sees.

## Four slots, a spherical shell, and one cubic mark

Let F(x)=(x^3−x)/6 and O(x)=(2x^3+x)/3. Use the four indices
```
a+u+v+w, a+u−v−w, a−u+v−w, a−u−v+w.
```
Take integral u,v,w and a>|u|+|v|+|w| so every index is positive. Conversely this integral chart is not every four-tuple: its three inverse Hadamard coordinates and the mean must be integral. Write N=u²+v²+w² and P=uvw. The four signed deviations have sum 0, square sum 4N and cube sum 24P, by expanding using the even-sign vectors of a tetrahedron. Hence exactly
```
tetrahedral sum = 4F(a) + 2aN + 4P,
octahedral sum  = 4O(a) + 8aN + 16P.
```
The quadratic read sees the sphere; the cubic reads the additional signed product. These same four directions cut out the tetrahedral sign chart inside the cubic coordinate lattice. The rhombic-dodecahedral (FCC) and truncated-octahedral (BCC) Voronoi models restrict the *deviation coordinates*, respectively to u+v+w even and to u≡v≡w mod 2.

## Sharp uniform increments at a fixed center and norm

The table gives the strongest uniform divisibility by a power of two for differences between two sums in the same shell and the indicated lattice stratum. It does not give a gcd for every individual shell.
 
| Deviation lattice | Product increment | Tetrahedral increment | Octahedral increment |
| --- | ---: | ---: | ---: |
| FCC (even coordinate sum) | 4 | 16 | 64 |
| BCC, odd sheet | 2 | 8 | 32 |
| FCC intersect BCC (all coordinates even) | 16 | 64 | 256 |

For FCC either all coordinates are even, or exactly two are odd, determined by N mod 4. In the latter case N mod 8 determines whether the even coordinate is 0 or 2 mod 4. The odd product is odd, so P is determined modulo 4. All-even products are 0 mod 8. Flipping the first sign of (1,1,2) gives an exact product change 4, proving sharpness. On BCC's odd sheet P is odd and (1,1,1) and (−1,1,1) differ in product by 2. On the common lattice write (u,v,w)=2(U,V,W). The parity of UVW is fixed by N/4 mod 4: it is odd exactly at residue 3, since the residue counts the odd coordinates. Thus the product difference is divisible by 16. The two triples (2,2,2) and (−2,2,2) make it exactly 16. Take a large enough to keep positivity in all witnesses. All three sharp divisibilities are realized even by a plane rotation with w fixed (use the rational rotation between the two equal-length pairs).

## A Pythagorean move, and the exact zero-cost boundary

For a primitive Pythagorean triple (r,s,h), the rational rotation (u,v)→((ru+sv)/h, (−su+rv)/h) is integral on its coincidence sublattice. Because h is odd, the output has the same two parities if r is odd (or swaps them if s is odd). Either way it preserves both solid-lattice conditions, but need not map all of either lattice to itself. It makes (6,8,2)→(10,0,2) using (3,4,5). At a=21 the corresponding positive indices are (37,17,21,9) and (33,29,9,13), with tetrahedral sums 10912 and 10528 and octahedral sums 43732 and 42196. The same solid sheet therefore permits a nonzero cubic correction of 384 and 1536.

At fixed w≠0 a plane move cannot change the unordered quartet and keep its cubic sum: equal cubic values imply equal uv, and together with u²+v² this makes the new pair the old one up to exchange or simultaneous sign reversal. Both operations just permute the four indices. At w=0 every integral plane move preserves the two sums. This is the actual two-square port for a local repair. It is different from the zero-cost *three*-square route: [Brady's seven-octahedron proof](https://arxiv.org/abs/1509.04316) pairs six values at three centers, cancelling each pair's cubic term and leaving a weighted ternary quadratic form, while using the seventh value to select congruences. Our four-slot chart spends fewer slots and therefore retains the product term.

## A proof target, not a conjecture verdict

For five tetrahedra, one possible construction is
`n = F(b) + 4F(a) + 2aN + 4uvw`.
An unrestricted fifth index or a varying shell is essential: common-sheet moves at fixed a,N,b can only reach one class mod 64. For seven octahedra the analogous fixed-shell moves with three parked terms cannot leave one class mod 256. A useful next test is to vary the free tetrahedral slot and the shell together while bounding the minimum index; a modular hit or a large supply of spherical points alone does not control that positivity bound. Neither general Pollock assertion is proved by these moves.
