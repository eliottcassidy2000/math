# Pack character cubes to exceed the coarse row ceiling

December 10, 2026. The seminar's row-budget ceiling \(2^{n-1}+2n\) for plus-type extraspecial groups applies to the full-matrix and first-coordinate coarse charts where all differences have only \(2n\) rows. That restriction is not intrinsic to sharp integral rank. We change the positive lattice without adding any rational directions.

For plus type of order \(2^{1+2n}\), \(n\ge6\), the sharp total rank \(2^{2n}+2n-1+2^n\) admits displacement
\[
 2^{n-1}+t_n,\qquad
 t_n=\begin{cases}2^{n-2}&n\text{ even},\\2^{n-3}&n\text{ odd}.\end{cases}
\]
In particular \(t_n>2n\) for every \(n\ge6\). The negative detector is still the original [parity cube](absolute_shtuka_hypercube_optimal_fixed_detector_20261210.md).

## Addressing the odd sources in a single block

Let \(Q=G/\Phi=\mathbf F_2^{2n}\) with the two named square generators per coordinate. For odd sites in the parity detector, exactly one generator per coordinate is active and sends that site to its even neighbor; the other is inactive. Select odd sites \(S\) with first bit zero. If \(n\) is odd also fix the second bit to zero, so that no two selected suffixes on coordinates \(2,\ldots,n\) are full complements. For even \(n\) two such odd sites cannot be suffix complements just by parity. The number of sources is \(t_n\). Glue all even sites and these odd sources on the detector side.

Order the quotient generator \(q_1\) first, where \(q_1\) is the inactive generator in coordinate one for these sources. The first block of the standard coarse lattice consists of all characters \(\chi(q_1)=1\). In that block give each selected \(S\) a character cube \(B_S\) of dimension \(n\):
* the \(n\) values on its active generators vary independently;
* the inactive value at coordinate one is fixed to one;
* the inactive value at coordinate \(i\ge2\) is the next bit of \(S\) in the cyclic suffix \(2,\ldots,n\).

These cubes are disjoint. For two distinct, noncomplementary suffixes, there is a coordinate in the cyclic suffix where the bits agree but the next bits differ. Their inactive generators at that coordinate agree, but the fixed values prescribed for that character coordinate differ. This is why a single look-ahead bit in the address suffices.

Write \(a_S\) for the indicator word of \(B_S\), and \(b_{S,i}\) for that indicator multiplied by the character-coordinate function of the \(i\)-th active generator. Their supports are inside the first block. All these words are protected characters: their sums against each coordinate of \(\chi\) vanish in \(\mathbf F_2\), since they are sums of polynomials of degree at most two over an \(n\)-cube, with \(n>2\). Their weight is divisible by four. They are independent as a family, since supports of different sources are disjoint and \(1\) together with the \(n\) coordinate functions is independent within a cube.

## First glue: enlarge the positive lattice

Start with the minimum coarse block lattice \(E_0\) in \((v_j,x_\chi)\) coordinates, with augmentation \(2\sum v_j+\sum x_\chi\). For a protected word in the first block lift with exact augmentation zero by correcting \(v_1\). Let \(C\) be the protected binary span of all \(a_S\) and all sums \(b_{S,i}+b_{S',i'}\) for arrows with the same even target. Enlarge \(E_0\) to \(E_+\) by adjoining halves of augmentation-zero lifts of a basis of \(C\). This is stable, since \(C\) is invariant modulo 2, and all local frames remain inside the old lattice.

In \(E_+/2E_+\) the image of the old reduction has exactly the extra relations \(C\); the independent added directions are the half-lift directions. The half-direction of \(a_S\) has action differences given, in character coordinates, by \(\chi(g)a_S\) for each generator \(g\). The old \(v_1\)-coordinate of this difference is zero modulo 2: it is half the number of points in \(B_S\) at which \(\chi(g)=1\), and that number is either \(0,2^{n-1},2^n\). Thus it gives the bottom class \(b_{S,i}\) at each of its active generators, and zero at the inactive ones (the character coordinate there is either \(a_S\) or zero). The labels \(b_{S,i}\) now coincide exactly for arrows sharing an even target, by independence and the relations defining \(C\). All their classes are fixed by the full action.

The remaining even sites can be embedded by choosing additional independent protected old character words modulo the span of all \(a_S,b_{S,i}\). The first block has protected dimension \(2^{2n-1}-2n\); subtracting \(t_n(n+1)\le2^{2n-2}\) still leaves at least \(2^{n-1}\) places for \(n\ge6\). Choose augmentation-zero lifts. The half-directions of the \(a_S\) are independent of all these old character classes. All images have augmentation zero and their span misses the old pure trivial row \(v_1\), because the old relations and bottom words are independent in character projection and the newly used half-directions are independent modulo the old lattice. This realizes the chosen negative detector submodule equivariantly in the first positive block.

## Second glue: the frame obstruction still survives

On the enlarged first block, \(q_1\) still reads exactly the old block augmentation parity in the \(v_1\) direction. Indeed all augmentation-zero lifts of \(C\) in this block belong to the rational \(-1\) eigenspace of \(q_1\), so their added halves have zero \(q_1-1\) difference in the new reduction. On old coordinates \(q_1-1\) has just the usual \(v_1\) difference \(\sum_\chi x_\chi\) modulo 2. The pure \(v_1\) residue survives, since \(C\) injects under character projection. The other coarse blocks have not changed at all.

Now outer-glue \(E_+\) and the negative detector by adjoining halves of the matched pairs for the selected odd sites and all even sites. The center negates the negative detector and tags all those added directions independently. A global fixed residual frame must therefore come from the pre-outer-glue sum. Its differences must match across the graph. At \(q_1\), the first-block difference is in the pure \(v_1\) row, disjoint from the graph image, so its first-block augmentation is even. In every other positive block all generator differences must vanish, since the graph was confined to the first. Each such block therefore has even augmentation by its standard block test. This contradicts a frame. The proper-subgroup frames remain integral, and neither enlargement adds rank.

The extra information is in protected address relations between distinct character cubes. The odd-to-even incidence is carried by diagonal character multiplication, while the augmentation still uses its original first-block test. This bypasses the \(2n\)-row budget without assuming that budget for every rank-minimal coarse lattice.
