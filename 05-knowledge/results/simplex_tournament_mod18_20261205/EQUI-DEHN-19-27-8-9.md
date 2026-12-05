# Equi-views: volume, angle primes, and the marked 19/27 to 8/9 handoff

This extends [boxes, cuts and moments](INTEGER-REPRESENTATION-ATLAS.md), the [Pythagorean corner packing](../dehn_corner_packing_leech_zero_sections_20261201/README.md), and the [odd-table flow and signed lift](ODD-TABLE-FLOWS-AND-SIGNED-LIFTS.md). The prior [size-15 square-sum transport](../chanpak_middle_out_square_sum_20261122/SQUARE-SUM.md) identifies the midpoint 12, and the [old reflection theorem](../../../01-canon/theorems/THM-4510-sum-graphs-as-reflection-orbits-pythagorean-zigzags.md) already supplies primitive Pythagorean Hamiltonian zigzags. The new issue here is which extra marks transport, and why equality of the smaller pictures does not lift automatically.

## 1. What the different “equi-” assertions permit

* **Equinumerous:** an arbitrary bijection of atoms. The [Royle et al. theorem](https://arxiv.org/abs/2204.01947) counts unlabelled tournaments and even graphs equally; even refers to automorphisms reversing an even number of oriented edges, not even vertex degrees. This is not a theorem of adjacency or metagraph equivalence.
* **Equimeasurable / equal volume:** same total volume, no cell correspondence prescribed. Integer boxes of volume N are already scissors congruent by rigidly moving their N unit cubes.
* **Equal volume implies *affine* equidecomposability:** triangulate the two polyhedra. Lay the two lists of tetrahedron volumes on one interval and refine at all their volume cuts. A tetrahedron can be subdivided into any prescribed positive volume shares: split one base edge proportionally, fan from the remaining base vertex, and cone from the apex. Pair the two corresponding refined tetrahedra by affine maps of determinant +1 (order the vertices consistently). This proves the affine assertion directly and is the exact geometric lift of the interval overlay. Those affine maps need not be rigid motions.
* **Rigid scissors congruence:** in Euclidean dimension three, volume and the Dehn invariant together classify it, by Dehn–Sydler; see [Schwartz's account](https://arxiv.org/abs/2502.03380). The Dehn invariant tracks surviving edge lengths paired with dihedral angles modulo rational multiples of π. A total volume cannot recover such an angle mark.
* **Equimomental:** equality of the first d index moments records equality under all polynomial probes of those degrees, not equality of lists, angles, or layouts. Under a common integer translation the binomial moments mix triangularly by Vandermonde's formula. Thus if lower moments agree, the first nonzero difference is unchanged by a common translation. Translating the pieces separately is not that operation. This is the signed replacement law from the representation atlas, not a new geometric scissors invariant.
* **Marked or equivariant equidecomposition:** a piece may be moved only if its labels or boundary action travel with it. For a finite set of constant colors, equality of color multiplicities is equivalent to a color-preserving bijection, but says nothing about gluing its boundaries. For disjoint colored polyhedral regions, requiring pieces to keep their color gives a separate volume/Dehn comparison in each color. For an action, orbit size alone is weaker than orbit structure and a marked generator.

## 2. A private-prime test for genuine Dehn invariants

For a primitive integral triple (a,b,c), take the corner tetrahedron with perpendicular legs (a,b,a). The only irrational edge length is a√2, since the others have lengths a,b,a,c,c. As in the old packing proof, applying a Q-linear length probe 1↦0, √2↦1 to its Dehn invariant retains a[θ], where
tan θ = √2 b/a.
The new readout of that angle is
exp(2iθ) = (a+b√−2)/(a−b√−2).
For the primitive consecutive-hypotenuse family a=t odd, b=(t²−1)/2, c=b+1, the imaginary-quadratic norm is exactly
a²+2b² = (t⁴+1)/2.
It is odd; **every prime factor is 1 mod 8**, since the residue of t has order eight at that prime. A prime dividing this norm but no other chosen norm detects this angle independently. Indeed such an odd prime divides one of a+b√−2 and a−b√−2 at a prime ideal above it, not both: a common odd prime ideal would divide both 2a and 2b√−2, contradicting coprimality. At that prime ideal the phase ratio has nonzero valuation, whereas all the other ratios have valuation zero. A rational multiple of π has root-of-unity phase and zero valuations.

This supplies an exact **linear-independence** test, more than the old proof that one corner has nonzero Dehn invariant. The odd legs 3,5,15 have norms 41,313,17·1489, respectively; private primes 41,313,1489 show that their projected angles and hence the three Dehn invariants are Q-linearly independent. In particular changing the rational quantities of those corner packets cannot cancel the 15-channel against the 3 and 5 channels. There is an infinite family: start at t=3 and choose each successive odd t to be a multiple of all earlier norms. Its new norm cannot share their prime divisors because t⁴+1≡1 at each of them. The prime supports are pairwise disjoint, proving independence on every finite subfamily.

One can even make the whole family **connected and of volume one**. Rationally shrink each tetrahedron until its volume is less than one. Attach a rational rectangular box below its triangular base (take the box's top face to contain the base) with the remaining volume. The union is a connected rational-coordinate polyhedron. Its Dehn invariant is the scaled tetrahedron's invariant since the box has zero Dehn invariant. Thus all these polyhedra are affinely equidecomposable by the preceding construction but pairwise not rigidly equidecomposable. This is a systematic number-theoretic extension of the six-copy obstruction, and its support rule does not say anything about existence of the degree-57 graph. In particular 19 and 27 both belong to a different mod-eight class from the prime factors of these projected angles.

## 3. The 19/27 equivalence carries the *whole central chart*, but not the halving count

Send 2^j mod 19 to 2^j mod 27. This is an isomorphism of the two marked 18-element unit groups. In both cases the central rows and columns, at (m−1)/2 and (m+1)/2, are ±2^8. The diagonal is 2^16 and the off-diagonal is −2^16. Thus the entire central 2×2 multiplication chart transports:

| | row pair | diagonal | off-diagonal | actual minus branch |
| --- | --- | ---: | ---: | --- |
| mod 19 | 9,10 | 5 | 14 | 5→14→7 |
| mod 27 | 13,14 | 7 | 20 | 7→20→10→5 |

The unit isomorphism even marks the four entries in their proper positions. It cannot see that 14 loses one binary place and 20 loses two. The failure is forced by the choice of positive integer representative: 3m−1 has valuations 3 and 4, so (3m−1)/4 has valuations 1 and 2. The all-residue table at 27 has **eight additional nonzero sites** not in the marked common unit sector, split by doubling into cycles of lengths six and two (valuation one and valuation two); adjoining zero gives a nine-site nonunit boundary. At 19 the only nonunit is zero. This is a real 8/9 count in the table, not a canonical identification with the square-sum vertices.

There is an actual affine splice between the **minus** integer block C(x)=(9x−5)/8 (word --E) and the **mixed** block B(x)=(9x+1)/8 of the previous note:
C(x+6)=B(x)+6.
The legal shortcut cylinders are translated as well: x=7 mod 8 for B becomes x=5 mod 8 for C. This is a block conjugacy, not an identification of their interior paths. On the minus block centered at its integer cycle, the three odd-to-odd checkpoints at even scale λ are
5+8λ → 7+12λ → 5+9λ,
using actual guards (1,2). Subtract the respective phase centers (5,7,5) to get the old 8→12→9 scale chart. This attaches the minus cycle to the square-sum motif by explicit changes of address.

## 4. The two square-sum halves are equal in size, not in their shell marks

For the path on [15] use
8,1,15,10,6,3,13,12,4,5,11,14,2,7,9.
The two shells 9 and 16 alone split it into four components. The shell 25 adds exactly the three bridges 10–15,12–13,11–14, assembling the path. The unused shell-4 chord is 1–3; it does not furnish a second Hamiltonian path (both original endpoints are forced, and using the chord would require breaking the old degree at both its endpoints with one deleted edge). This is the old 3²+4²=5² zigzag in explicit boundary language.

Cut at 12. Each side has seven edges, but the two shell histograms at (9,16,25) are **(2,3,2)** and **(2,4,1)**. Even if individual edges can be rearranged arbitrarily, the halves cannot be reassembled with all shell labels preserved: the discrepancy is one 25-edge in place of a 16-edge. Their j-th edge-label moments differ by 25^j−16^j. This provides a discrete model of the difference between matching the size and matching additional invariants; the histogram is not a Dehn invariant, and the two seven-edge subpaths are not literal Collatz arcs. This is precisely the same distinction as the central table isomorphism that did not preserve actual halving.

The [exact count and Fano organization of the repeated signed histories](SIGNED-COLLATZ-70-EQUIFIBRES.md) gives another equi-level: same actual endpoints and same duration, but many inequivalent ordered realizations.
