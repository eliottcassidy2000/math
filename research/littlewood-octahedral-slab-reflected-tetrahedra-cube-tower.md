# One octahedral slab, two reflected tetrahedra, and a cube tower that swaps its two sheets

Continue the [Platonic and pointed-tournament five-object chart](https://github.com/eliottcassidy2000/math/blob/40e08a9baea089e9130489f0d047c499b7e96015/05-knowledge/results/platonic_dual_five_mixed_pollock_ogg_20261209.md), the [cube/FCC/BCC center cosets and Petersen routing](https://github.com/eliottcassidy2000/math/blob/40e08a9baea089e9130489f0d047c499b7e96015/research/cauchy-parity-solids-tournament-cube-petersen-routing.md), the [four-slot Pythagorean shell cost](https://github.com/eliottcassidy2000/math/blob/40e08a9baea089e9130489f0d047c499b7e96015/research/fermat-pollock-pythagorean-shell-parity-price.md), and the [actual ternary-tournament ordinary tower](https://github.com/eliottcassidy2000/math/blob/40e08a9baea089e9130489f0d047c499b7e96015/research/hardy-ternary-tournament-ordinary-rungs-three-four.md). The short ordinary towers below belong to the smaller five-object dictionary, not that nine-vertex ternary example.

## The reflected pair removes the cubic mark, but the parity sheet survives

Let F(x)=(x³−x)/6, the tetrahedral count with shifted index, and O(t)=(2t³+t)/3, the ordinary octahedral count obtained by summing centered-square sections. A mixed total with one octahedral stack and a reflected positive tetrahedral pair is exactly
```
N(t,a,u) = O(t)+F(a+u)+F(a−u) = O(t)+2F(a)+a u².
```
Use t>0 and a−|u|≥2. This is a one-dimensional reflected port, not the archived four Hadamard offsets whose signed product survives. Regard (t,a,u) as the three index coordinates. Then N mod 2 is t+au, so reflection u↦−u is invisible to the index parity, but the different solid-center cosets are not.

Keep the old mark (1,0,0). The simple cubic class {100} yields odd totals; shifted BCC {100,011} also yields odd totals on both sheets, since t=1+a and u=a mod 2. The shifted FCC classes {100,010,001,111} produce exactly one odd branch (100) and three even branches. This time the old 3+1 partition is seen directly by the actual mixed cubic, not just by counting center marks. Unshifted FCC reverses that split, and unshifted BCC is even.

These are exact local images, not just congruence necessities. Fix the center and offset in any marked parity branch with a−|u|≥2. The difference O(t+2^j)−O(t) is 2^j mod 2^(j+1) for j≥1, by expansion and the odd denominator 3. The positive octahedral index in the prescribed parity can therefore realize every residue of the resulting parity mod 2^k, exactly once per index period. The cube, rhombic-dodecahedral FCC and truncated-octahedral BCC language refers to **the center lattices** from the archive; it does not assert a dissection into those three solids or a positive global representation theorem.

## The cube's actual ordinary automorphism swaps two different subgroups

Let B be the 48 signed permutation matrices on the cubic frame. Use binary characters e=parity of the coordinate sign changes, s=parity of the coordinate permutation, and d=e+s=determinant sign. The two tetrahedral sets of cube corners are given by xyz=+1 or −1. The kernel of e preserves each tetrahedron; the kernel of d is the proper rotation group. The third binary kernel is ker(s).

Since −I is central of determinant −1, B=(C2)×ker(d), and ker(d) is S4 acting on the four unoriented body diagonals. The character s on ker(d) equals the sign of that S4 action: coordinate sign flips of even parity act as double transpositions, while a quarter-turn acts as a 4-cycle. Every automorphism of B fixes the central involution, induces an inner automorphism on S4, and, after removing that inner part, is a map (z,g)↦(z+f(g),g). The only nontrivial f is the sign. Thus Aut(B) is again C2×S4, but its outer generator is the actual shear
```
tau(M) = (−I)^s(M) M .
```
It fixes s and exchanges e and d. That is one fixed kernel and one dual pair at an ordinary automorphism rung; both isomorphic subgroup copies of S4 really occur, and their common A4 is fixed pointwise. The group type repeats under iterated ordinary Aut, and no rung of this abstract orbit is complete (the center persists). This is not a claim that the inner maps are isomorphisms: the center is in their kernel.

There is a geometric obstruction to conflating this with a cube symmetry, even allowing **all** permutations of its eight corners. The proper rotation group is transitive on those corners, while the tetrahedron-preserving kernel has two orbits of four. A relabeling cannot conjugate permutation groups of different orbit sizes. Thus the outer shear really is invisible to a coordinate or tournament relabeling that retains this action.

## The five pointed tournament objects, and exactly what their towers forget

In the old chart a bare directed triangle is self-converse. Adding a marked root gives four classes, according to its out-port count r=0,1,2,3. Converse sends r to 3−r. In particular the two dual pairs here cannot individually become self-converse while the root is fixed: an anti-isomorphism fixing the root would equate its outdegree and indegree, impossible with three incident arcs. More generally an anti-automorphism has at most one fixed vertex because an arc joining two fixed vertices could not reverse (see [Eplett's self-converse framework](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/ED7BC2A1F6FF2D7F31547D771CE69B80/S000843950005743Xa.pdf/selfconverse_tournaments.pdf)). The known count is thus one fixed axiomatically unpointed object plus two forced pointed pairs. Forgetting the root merges the two strongly connected middle classes, so those five are not five unmarked tournaments.

The bare triangle and the source/sink attachments have automorphism group C3, because the cyclic child rotation survives. The two middle attachments have trivial group: a proper nonempty subset of 3 children cannot be invariant under a nonidentity cyclic rotation. Their ordinary group towers are therefore C3→C2→1 and 1→1 respectively. **Five marked objects give only two ordinary tower profiles**; even the fixed object cannot be separated from its extreme dual pair by that profile. Conversely every anti-isomorphism of a genuinely self-converse tournament induces a group automorphism by conjugation, but an arbitrary group automorphism need not be induced by any relabeling, as the concrete cubic frame just showed.

Thus the solid flag map, the pointed tournament converse chart, and the cube-group tower distinguish three different operations: refinement splits a pair, forgetting a mark can merge a pair, and an outer automorphism can exchange two subgroups even though the old geometric action distinguishes them. The mixed slab identity supplies an independent arithmetic test of the marks. It does not assert that two solid species are carried into one another by rotation, or prove an unrestricted Pollock conjecture.

Finite checks: 2,288 choices of a, u, modulus and t-parity verified the exact reflected identity and parity-class image; the 48 signed permutations independently checked the character shear and the transitive versus tetrahedral corner orbits.
