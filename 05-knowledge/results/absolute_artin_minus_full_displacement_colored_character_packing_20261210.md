# Colored character cubes reach full minus-type displacement

December 10, 2026. Extends [the packed plus construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796900796756909), [punctured character cubes](absolute_artin_punctured_character_cubes_quarter_optimum_20261210.md), and the [quaternion-uniformizer detector](https://github.com/eliottcassidy2000/math/commit/ea6bbd28b00af1a01ce2b121a1983d90ffa2c6a9). Changing the positive lattice beyond one preimage layer removes the row-budget ceiling on the minus side as well.

For minus-type extraspecial \(G=Q_8*D_8^{n-1}\), **\(n\ge7\)**, the full rational detector budget \(2^{n+1}\) is attained as central mod-2 displacement at the sharp total rank \(2^{2n}+2n-1+2^{n+1}\). This is globally maximal since the rational image of the central difference at that rank has dimension \(2^{n+1}\). The finite Artin result is independent of analytic coefficient descent. The small cases \(3\le n\le6\) are not settled by this construction.

## A support for each of the two top colors at every site

Put \(m=n-1\). Use the baseline quaternion-uniformizer lattice on the square cube of sites \(S\in\mathbf F_2^m\), with two top and two bottom colors at each site. Every residual generator difference goes from top to bottom. The two quaternion axes at a site are active on each top basis color, as is precisely one square axis per coordinate; the other square axis is inactive. This gives \(d=m+2=n+1\) active axes per site, fixed for its two colors.

In the rank-\(2n\) elementary character space, give each site \(S\) a character cube of dimension \(d\). Its active coordinates are free. Its inactive square coordinate at \(i\) is fixed to the next bit of \(S\) in cyclic order, optionally XOR with a fixed bit (all-zero offsets suffice). As in the plus construction, distinct noncomplementary sites give disjoint cubes. Complementary sites give cubes intersecting in a two-dimensional affine plane: all square character values are fixed at the intersection, and both quaternion values are shared free coordinates.

There is one exceptional site whose inactive values are all zero. Do not puncture its cube. For every complementary pair, puncture just one of the cubes, choosing the nonexceptional member when necessary: remove the fiber given by two active square bits having their collision values. This removes the whole intersection, leaving the three other patterns in that bit pair. Choose a separate set of three free bits \(c_1,c_2,c_3\) on each cube, disjoint from its puncture controls when there are any. Split its remaining support by the two color fibers of
\[
                              c_1+c_2c_3 .
\]
Each fiber has four points on these three bits and affinely spans the three-bit cube. The other factors (all free, or the puncture pair with one pattern deleted) each affinely span their own cube.

For a nonexceptional site designate one of its inactive coordinates fixed at 1 as the coarse row for all characters of its two supports. For the exceptional site, use two other free bits as marker controls (disjoint from its color bits); remove their 00 pattern and mark the remaining characters by the first of this pair that is 1. This removes the zero character and leaves a spanning marker-pair support. All characters outside the selected supports can be assigned to any coordinate at which they are 1. Thus every nonzero character has a valid unit coarse mark.

## Protected counts in every marked row

On each of the disjoint site-color supports, use as words its indicator and that indicator multiplied by any one active character coordinate. These \(d+1\) words are independent on their support by the affine spanning just proved; supports for different site-color pairs are disjoint.

The rowwise count of the ones of any binary combination of these words, **also after multiplying by any one generator character**, is divisible by four. To check it, fix the controlled bits (three color bits and at most two puncture or marker bits). In a specified allowed row the number of such assignments is even, because each color fiber has cardinality four and the other restrictions are on disjoint bits. There are at least \(d-5\ge3\) uncontrolled free bits. Before or after the extra generator factor, the function on them is a product of at most two affine-linear functions. If there are at least four free bits, each individual count is divisible by four. With exactly three, the only case not automatically divisible by four is when two independent linear constraints are imposed; then the count is exactly two for **every** controlled assignment, because their linear parts are unchanged. Summing an even number of these gives divisibility by four. The same argument applies to any combination across supports by disjointness.

## Two gluings preserve the full action and the trace

Start with the sharp-rank coarse lattice whose parity relations assign each character to its marked unit row. In coordinates \(u_j,x_\chi\) its augmentation is \(\sum_j u_j\). For bookkeeping put \(v_j=(u_j-\sum_{\chi\ {\rm marked}\ j}x_\chi)/2\). The difference of an old vector has only \(v\)-coordinates mod 2, and the sum of its diagonal generator differences is its augmentation parity.

For each top basis vector \(s\) let \(a_s\) be its indicator word. Let \(b_{s,g}=\chi(g)a_s\) for each active generator \(g\); the inactive ones are zero or \(a_s\). The \(b_{s,g}\)'s together with the \(a_s\)'s are independent by the support spanning. Map the span of the \(b_{s,g}\)'s to the actual bottom detector space by \(b_{s,g}\mapsto(g-1)s\), using the full two-color map, not just identification of equal neighbors. It is onto because one of the quaternion differences surjects from the top to the bottom at each site.

First enlarge the coarse lattice by halves of augmentation-zero lifts of the span of all \(a_s\) and of the kernel of this bottom map. Choose \(u=0\) and the binary character words as lifts. All old relations have zero \(v\)-coordinates mod 2, and the generator difference of any new half-vector also has zero \(v\)-coordinates: each is half a row-count after one extra character factor, already divisible by four. The source halves now have the required detector differences given by the independent bottom quotient classes. They embed the **entire** residual detector as a submodule in the enlarged coarse reduction, with zero \(v\)-coordinates and augmentation zero. The full old diagonal trace test survives, since both the newly halved vectors and all their differences have zero \(v\)-coordinates.

Then outer-glue the entire detector to that embedded module. The center negates the detector, so it reads every added half-direction independently, and any residual fixed frame must come from the unglued sum. Its positive differences would have to be in the graph image and hence have zero \(v\)-coordinates. Their diagonal trace forces even augmentation, ruling it out. Local frames survive both enlargements from the original coarse extension.

The two-color split is not a duplication of the character cube: it shares a spanning active-coordinate support through a nonlinear binary color, and the row counts survive because the free bits still carry the requisite degree-two divisibility.

## At \(n=5\), let the two color supports overlap but keep their readings independent

The disjoint-color requirement is unnecessarily strong. The [small-support obstruction](https://github.com/eliottcassidy2000/math/commit/c0c2ac216ffa18fe1f04637b091aecf86abfdb98) prevents disjoint full-span \(4\)-divisible colors from leaving a puncture at \(n=5\). Overlapping colors avoid the obstruction. The construction below attains the full displacement \(2^{n+1}=64\) at \(n=5\), at sharp rank. It uses **integer sums of protected lifts**, not binary indicators of their unions.

### A six-dimensional two-color template

A site has four active square bits \(x=(x_1,x_2,x_3,x_4)\) and two free quaternion bits. Use the two support indicators on the square bits
\[
 f_1=x_1x_2+x_3,\qquad f_2=x_3x_4+x_2+x_3.
\]
Each set \(f_j=1\), with the quaternion bits free, is the disjoint union of two affine four-flats: branch on \(x_1\) for the first and on \(x_4\) for the second. Each flat has one additional independent affine equation. Therefore every count of one or two affine factors on either support is divisible by four. This also holds after any affine change of the four square bits.

Both colors' indicators and their products with all six active coordinates are jointly linearly independent. For the square part, the ten functions \(f_1,f_1x_i,f_2,f_2x_i\) have binary rank ten. A short replay uses words in which bit \(x\) records the function at the square mask \(x\in[0,15]\); the ten words are
\[
 (30840,10280,18504,28784,30720,52284,34856,52236,49200,52224).
\]
Eliminating highest bits in this order gives pivot indices \(14,13,12,11,6,15,10,5,4,3\). The remaining four product words use the two independent quaternion variables multiplied by \(f_1,f_2\); their coefficients cannot cancel each other or the constant square part. The unused square masks are exactly \(\{0,1,7,8,9\}\).

### Mark the zero site without having to split either color by rows

Use the cyclic inactive-bit rule from above on all nonzero sites. At the zero site instead set **all its inactive bits to one**. Every site now has an inactive bit fixed to one, so use a single valid marked row for both template supports of that site.

Between nonzero sites the only collisions are complementary pairs, with one forced square mask on each side (both quaternion bits remain free). The changed zero-site cube also intersects a nonzero site's cube exactly when every zero bit of that site's cycle is followed by a one. For four coordinates these sites have weight three or four, or are the two alternating words with masks 5 and 10. The weight-three or weight-four collision has at most two possible square masks in each site. For the two alternating sites, their overlaps **in the zero site's square coordinates** are the flats \(x_1=x_3=0\) and \(x_2=x_4=0\). The untransformed template's holes contain two points in each flat, respectively \(\{0,8\}\) and \(\{0,1\}\). The remaining collision in each alternating site therefore consists of at most two square masks.

Assign these residual zero-site collisions to be excluded in their nonzero sites. For each complementary pair of nonzero sites, in addition choose one side to exclude its pair-collision mask. Thus no site is asked to exclude more than **three distinct square masks**. The template can do this after an affine change of its square coordinates: any three distinct points of the binary affine space are affinely independent, and the template has five holes. The zero-site template stays untransformed. This makes the two-color union supports disjoint *between sites*, but not within a site.

### Why overlap is legal for integral gluing

Use each protected indicator and label word as an **integer** lift with zero trivial coordinates. Its marked count, and its count after multiplication by a single generator character, are divisible by four, by the four-flat decomposition. For any relations in the span, choose integer linear combinations of these lifts (exactly as written, without reducing an overlapping coefficient from 2 to 0). Both divisibilities are then preserved by ordinary integer linearity. In the old \(v_j\)-coordinates, this means every lifted relation and every generator difference on its half has zero old-row projection modulo 2. The binary character projection is still the required linear combination; integral lift choices are what avoid a spurious cross term from XOR.

The labels for different site-color sources are independent by the template rank certificate and intersite disjointness. Now halve the source indicators and the kernel of the label-to-detector-bottom map, exactly as in the general construction above. Use its quotient to embed the entire detector, and outer-glue. All outer images have zero old-row coordinates, so the same diagonal trace excludes a residual global frame. The center moves all 64 glued detector directions independently.

Thus the mod-four obstruction for **disjoint** colors is real but is not a no-go result for this Artin lattice construction. It can be bypassed by an overlapping presentation with independent readings and consistent integral lifts. The case \(n=4\) is still not covered here.
