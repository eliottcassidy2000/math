# The 5-to-25 swap sees two different order-16 groups

The [Pisano–Leech clock](../pisano_quaternion_three_geometries_20261202/README.md) has a half-turn interchanging the residues 5 and 25. Its lift has an order-eight clock generator and a reversal that inverts that generator, giving \(Q_{16}\). In the Moore graphs, there is a different, literal 5-to-25 promotion: one pentagon and one pentagram in the Petersen graph become five of each in Hoffman–Singleton. A shore exchange exists in both cases, but the relations are different.

## Petersen: order four

Use two 5-cycles with edges of steps \(\pm1,\pm2\) on coordinates \(x\in\mathbb F_5\), and the matching from \(x\) on one side to \(x\) on the other. Exchange the shores and multiply the coordinate by 2 on each. This preserves the matching and exchanges the internal step sets. Its square is \(x\mapsto-x\) on each side, and its fourth power is the identity. For any exchange of these two marked shores, the cycle isomorphisms are affine and the matching forces the same affine map on each side. Its slope is \(2\) or \(-2\) and its square has slope \(-1\); hence every such exchange has order four.

## Hoffman–Singleton: an order-eight exchange, but not quaternionic

Use the [Robertson–Hafner model](https://www.math.auckland.ac.nz/~hafner/his.pdf) with \(P_{h,x}\), \(Q_{i,y}\), where all coordinates are in \(\mathbb F_5\). Inside each fixed \(h\) the step is \(\pm1\), inside each fixed \(i\) it is \(\pm2\), and the cross rule is \(y=x+hi\). The [earlier ten-cell argument](../collatz48_ogg_carries_hoffs_ten_20261130/README.md) already shows that every shore exchange has order eight. The cells are the connected components induced on each shore; an automorphism respecting the unordered shore partition automatically preserves the ten-cell system. We extend that result to the full shore-partition normalizer, to the fixed graphs, and to the conjugacy test suggested by the Pisano clock.

Any map in the normalizer has affine site-coordinate maps inside the cells, since those are cycle isomorphisms. The cross rule forces a common site slope \(c\). If both shores are preserved, \(c=\pm1\), and if swapped, \(c=\pm2\). In the second case, write the two index maps \(f(h),g(i)\) and the site offsets \(u_h,v_i\). Substituting an edge gives
\[
u_h-v_i=c\,hi+f(h)g(i).
\]
Taking a rectangular difference yields \((f(h)-f(h'))(g(i)-g(i'))=-c(h-h')(i-i')\), so the index maps are affine with slopes \(a,b\) and \(ab=-c\). In the preserving case the same calculation has \(ab=c\). In both cases the intercepts of \(f,g\) and one common additive constant determine all the site offsets uniquely, and all five choices of each are permitted. Thus there are 1,000 maps of each shore type. Dropping the intercepts and constants is a homomorphism to the homogeneous maps: all maps are affine on each two-coordinate shore, and their homogeneous matrices compose with the shore permutation. The kernel has order \(5^3\), and the homogeneous maps form a section of order 16.

For this order-16 section let
\[
r:P_{h,x}\mapsto Q_{h,2x},\quad Q_{i,y}\mapsto P_{3i,2y},
\qquad
s:P_{h,x}\mapsto P_{2h,x},\quad Q_{i,y}\mapsto Q_{3i,y}.
\]
Then \(r^8=1,\ s^2=r^4,\ rsr^{-1}=s^{-1}\). With \(u=sr^2\), this becomes \(u^2=1,\ uru^{-1}=r^5\). The 16 normal forms \(r^i u^j\) are distinct: the group is \(C_8\rtimes C_2\) with action 5, **not** the Pisano \(Q_{16}\). In fact no automorphism of the shore normalizer can invert *any* shore exchange \(\sigma\). Its square acts on the two cell labels by affine maps with the same slope \(-c\) of order four. Conjugation by another affine map preserves a slope, and interchanging the two shores merely exchanges two equal slopes. Inversion would change \(-c\) to its distinct inverse. The quaternion relation fails for a structural reason: the cross-arrows carry a bilinear multiplier, not just two exchanged labels.

## What actually stays fixed

On either 25-vertex shore, \(\sigma^2\) is an affine triangular map with distinct linear eigenvalues \(-c,-1\), neither equal to 1. Therefore it has exactly one fixed point per shore. Then \(\sigma^4\) has eigenvalues \(-1,1\) and fixes an affine line of five points on each shore. These are full cells: the first (cell) coordinate of \(\sigma^4\) has slope \(-1\) and its fixed set has five points. They induce one pentagon, one pentagram, and the full matching between them, hence a Petersen graph. This classifies the cycle type of every shore exchange as \(2^1\,4^2\,8^5\). Its involutory fourth power fixes five vertices on each 25-vertex shore. By contrast the Pisano half-turn fixes the neutral **residue**, but acts without fixed vertices on the sixteen selected clock sites. A fixed color or cell is not a fixed point.

## Degree 57: what the analogy rules out, and what it does not

There is an elementary obstruction to copying the Pisano half-turn directly as a fixed-point-free involution of **any** nontrivial diameter-two Moore graph. If \(v\) and its mate were not adjacent, their unique common neighbor would be fixed. Therefore all mates would be adjacent. Any other edge and its image, together with the two mate edges, make a four-cycle, impossible. In particular an automorphism that exchanges two complementary shores can never have order \(2\bmod4\): its odd power of order two would still exchange the shores, and hence be fixed-point-free.

For degree 57 specifically, [Ishida's preprint](https://arxiv.org/abs/2606.29183) reports a stronger no-involutions theorem. Conditional on that result, **no even-order swap of complementary shores** can be an automorphism of a degree-57 Moore graph at all. This note does not reprove that stronger theorem or decide existence. It gives a concrete rule for construction searches even without the preprint: do not impose the literal Pisano half-turn on the site graph; if it is useful as a swap of labels or of test charts, distinguish that from an adjacency-preserving swap of actual vertices.

The replay checks the 2,000 affine formulas against every pair of vertices, verifies the 16-element section and the fixed-point counts. The rectangle argument proves exhaustiveness within the marked shore normalizer; it does not classify the entire unmarked Hoffman–Singleton automorphism group.
