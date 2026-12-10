# The last minus-type cube: full displacement at n=3 by a hybrid chart

December 10, 2026. The minus-type extraspecial group \(Q_8*D_8*D_8\) attains **all 16 central displacement directions** at its sharp total rank 85. This closes the full-displacement construction for minus type \(n\ge2\), with the [rank-nine \(Q_8\) exception](https://github.com/eliottcassidy2000/math/commit/d0b0fa3d86dd61622f2293f36b67c274c3e72a1b) having maximum three. See [\(n=2\)](absolute_artin_minus_full_matrix_cube_star_optimum_20261210.md), [\(n=4,5\)](absolute_artin_minus_full_displacement_colored_character_packing_20261210.md), and [the \(n=6\) splice](https://app.slack.com/archives/C0CR5PHT4LR/p1796900864202259). This is finite Artin descent, not an analytic absolute shtuka.

Use the quaternion-uniformizer detector on the four square sites \(0,1,2,3\), with top and bottom planes of dimension two at each. The paired square maps go top-to-bottom at their neighbor, and the quaternion maps go top-to-bottom at the same site; no map moves the bottom. The hybrid chart sends **six** bottom coordinates (sites 1,2,3) into ordinary discrepancy rows, and only the remaining **two** (site 0) into an enlarged protected character row. The full-packing problem is replaced by a small two-output certificate.

## The rank-six coarse base and correction of integral lifts

Order the axes \(a_1,b_1,a_2,b_2,i,j\). The first coarse row is marked by \(a_1\). Among characters with \(\chi(a_1)=0\), place all nonzero ones using the [rank-five spanning row partition](absolute_artin_universal_action_matrix_coarse_chart_20261210.md) on the other five coordinates. For each of those rows also give it the character with \(a_1=1\) and its own coordinate 1, all other coordinates zero. The remaining 27 characters with \(a_1=1\) are the fat first row. Every row spans the full six-dimensional dual: the first has \(27>16\) points in its affine section, and each other row adds an independent sixth point to its old span. Thus the action-difference map \(D\) is onto all \(6\times6\) matrices mod 2. This unit-mark coarse chart has the usual \(v\)-discrepancy coordinates and augmentation equal to the diagonal sum, and rank 69.

We will use a helpful lifting observation. If a binary character word \(w\) is protected, i.e. \(D(w)=0\), take any integral lift with trivial coordinates zero. Each row count after multiplying by a generator character is even. Adding twice a binary correction \(c\) changes the halved count matrix by exactly \(D(c)\). Surjectivity thus lets us choose a lift whose row counts against **each generator character are divisible by four**. In particular its unweighted row counts are divisible by four, because each marked row's own generator is constantly one. This lift has zero old \(v\)-coordinates mod 2, and its half has zero old \(v\)-differences for every generator. The correction can use more rows than the binary support; it does not change the binary word.

## Two protected bottom coordinates from one fat row

Index the fat row by the 27 five-bit masks
\[
 (0,3,5,6,7,9,10,11,12,13,14,15,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31)
\]
on \((b_1,a_2,b_2,i,j)\), with \(\chi(a_1)=1\). On this row let \(K\) be the binary words from the eleven polynomials \(1+\sum_{\ell=1}^5 x_\ell\) and \(x_i x_j\) for \(i<j\). They vanish at the five omitted unit masks. Extended by zero to the whole five-cube they have degree at most two, so their products with up to two affine functions have even sum. Consequently each such word and each of its generator labels is protected in the original coarse lattice.

For the six top colors at sites \(0,1,2\), choose source words with these bitset masks (bit zero is the first fat-row point):
\[
 (48649731,60002950,116430922,125213522,17890130,210528).
\]
Their coefficient masks on the eleven-polynomial basis just given (pairs in lexicographic order) are \((2029,534,626,850,978,216)\). Define two binary linear readings by dot products with the masks \(125677079,89403976\). On the source words they both vanish. On the six words obtained by multiplying a source by \(1,x_1,\ldots,x_5\), the two-bit outputs packed in that order are respectively
\[
                         (2304,\ 3584,\ 4,\ 12,\ 64,\ 192).
\]
This is the entire finite certificate: evaluate by parity of bit intersections. The six packed outputs are independent. They give exactly the detector images into the two bottom colors at site 0: quaternion \(i,j\) read the two local top colors with columns \((1,2)\), \((2,3)\); the downward square generator from site 1 or 2 reads its two top colors with columns \((1,3)\). The first output in each packet is zero, so the constant mark \(a_1=1\) has zero protected effect as required. Top colors at site 3 have zero protected effect.

Now take the kernel of the two readings on the span of all these source and label words (the source words already lie in it), lift a basis by the integral correction above, and adjoin its halves to the coarse lattice. Include the six independent source words in that basis. As old binary classes, the label words modulo the kernel give exactly the two protected bottom coordinates. In the enlarged reduction the source halves read these two protected coordinates in the required way, with zero old-row differences. The source halves have the indicated invariant old differences, since their labels were protected. For other inner halves we need only that their old-row parts vanish, as ensured by the lift choice; no claim is made that their other residual components are fixed. The old diagonal augmentation test therefore survives.

## The ordinary six rows and the outer glue

Send the bottom colors at sites 1,2,3 to the ordinary discrepancy space via the invertible row masks \((22,55,59,44,46,50)\) from the [14-direction certificate](absolute_artin_minus_full_matrix_cube_star_optimum_20261210.md). These rows give trace zero on the ordinary outputs of **all** eight top colors in the baseline lattice: for the two top colors at site 0, the ordinary square up-map is the same invertible color transform on both outgoing coordinates, so the previous separate trace tests on the two colors of the bottom at site 0 also test their entire transformed plane. All other ordinary arrows are exactly as in that certificate.

For each top color add an ordinary coarse lift of these trace-zero difference columns, using surjectivity of \(D\). Combine that lift with its half-source if the protected component is nonzero. This and the bottom assignment give a full equivariant injection of the detector reduction into the enlarged coarse reduction: the bottom injection is direct, and any nonzero top combination has a nonzero bottom difference in the quaternion axes. All lifts have augmentation zero.

Outer-glue the entire detector. The center's displacement is all 16 directions, forcing residual fixed representatives to be unglued. The detector has length two, so its difference in any fixed-frame equation lies in its **bottom** plane. Therefore only bottom graph relations can appear; this uses no length-two hypothesis on the enlarged coarse side. Their protected component has zero old-row projection, and the trace on their six ordinary components vanishes for every detector input by the marking test. The coarse diagonal trace is still augmentation parity, so an augmentation-one fixed frame is impossible. Proper-subgroup frames survive both enlargements, and the rational rank is unchanged.
