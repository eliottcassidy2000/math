# The cubic tournament probe and the four-even tetrahedron

Bridges the [inherited Haar product](chanpak_archive_target_windows_20261117/HAAR.md), the [signed square hinge](marked_24_fork_aliquot_and_signed_hinge_20261207/README.md), the [reciprocal simplex ledger](prime_cycle_surfaces_20261207/DIMENSIONS.md), and the latest [24/25 prime-knot note](rh_24p25_weighted_prime_knots_archive_20261209.md). The results below are local identities and an all-order support classification, not an all-height Chan–Pak or an independent RH proof.

## 1. Four coefficients are the radial reading of the eight tilings

Choose three named binary switches \(e_1,e_2,e_3\). Let \(h(S)\) count Hamiltonian paths after flipping exactly the switches in \(S\), and \(M_j=\binom3j^{-1}\sum_{|S|=j}h(S)\). The full marked response is
\[
C=\sum_{S\subseteq[3]}(-1)^{|S|}h(S)=M_0-3M_1+3M_2-M_3.
\]
So the coefficients attach to **layer averages**, not to four arbitrary isomorphism classes. A rooted tetrahedron has three non-root vertices; the faces containing the root (including the root alone and the full simplex) are indexed by exactly these same eight subsets. This explains how the three free chord bits and the four radial layers coexist without identifying an arbitrary tetrahedral face with an oriented graph.

On four vertices the [Grinberg–Stanley odd-cycle formula](https://arxiv.org/abs/2307.05569) is simply \(H=1+2C_3\), where \(C_3\) counts directed triangles. For triangle signs measured around its perimeter, its indicator is \((1+s_1s_2+s_2s_3+s_3s_1)/4\), hence quadratic. Thus every third mixed response vanishes on four vertices, independent of the three chosen arcs. In particular the four-vertex tiling carries the cube, but its Hamiltonian count cannot see the top character.

## 2. Exact first detection: the outside return to an open four-vertex path

Fix the Hamiltonian spine \(1\to2\to3\to4\). The three free chords have underlying path \(3-1-4-2\); mark their positive orientations along this path. In any larger tournament, the mixed response to those same three marked arcs is
\[
C=2(W_+-W_-).
\]
To define \(W_+\), sum over simple directed paths returning from 2 to 3 through an **odd** number of internal vertices outside the four marked vertices. Each return is weighted by the Hamiltonian-path count of the induced tournament on the unused vertices (empty has count 1). \(W_-\) swaps the return endpoints. This is a marked orientation, not an unlabelled count of possible attachments.

Proof: expand \(H\) as the weighted sum over disjoint odd directed cycle packs, a weight 2 per selected cycle. Any pack missing one marked edge cancels pairwise in the alternating sum. If all three are used, the degree-two constraint in the pack puts them in one coherent directed path. The cycle is odd exactly when its outside return uses an odd number of internal vertices. All spectator packs sum to the Hamiltonian count of the unused tournament. The two coherent orientations occur at opposite corners of the three-cube, with opposite signs.

This needs at least one outside vertex. For an explicit five-vertex board orient all unmarked edges according to \(1,2,5,3,4\), so \(2\to5\to3\) is present and the reverse return is absent. The original four-vertex spine survives on its induced set. For masks in binary order, with bit 0 on \(3\to1\), the \(H\)-lists on the old and extended boards are
\[
(5,3,5,5,3,1,5,5),\qquad
(13,5,15,11,5,1,11,9).
\]
They give responses 0 and 2, respectively. Thus an outside fifth vertex is both necessary and sufficient to read this cubic channel. Appending \(k\) cyclic triangles as later ordinal-join blocks multiplies the response by \(3^k\), without changing any of the old arc choices.

**All-order support classification.** A prescribed nonempty graph of marked arcs can have a nonzero full mixed Hamiltonian response on some augmented tournament if and only if it is a disjoint union of paths (isolated vertices ignored). If a vertex has degree at least three, no cycle pack can use all marked arcs. If the marked support contains a cycle, a pack using all of it must use exactly that cycle as a component. Even cycles are excluded; for an odd cycle, reverse that cycle and flip its marked arcs. The pack weight stays unchanged and the alternating sign reverses. Conversely for each path of even length close it by a fixed end-to-start arc; for odd length add one outside vertex and close through it. In either case one coherent orientation has exactly one qualifying return, giving signed magnitude 2 in that block. Take the ordinal join of these blocks. Hamiltonian counts multiply, and the mixed response has magnitude \(2^c\) for \(c\) marked paths. Thus a cycle may contribute to the count while being invisible to the full mixed test on its own arcs. The probe reads an **open forest plus its return**, not the closed cycle in isolation.

## 3. The fourth signed square can fail in two different ways

The old \((-1,5,-7)\) row has increments \(6,-12\), but its square readings are \(1,25,49\), two visible increments of 24. At the fourth slot the cubic probe reads
\[
1-3(25)+3(49)-y^2=73-y^2.
\]
The extrapolated square-position \(73=8^2+8+1\) is also the next projective-order expression after \(q=2,4,8\) gives \(7,21,73\). It is not a square. The nearest square below and above are 64 and 81, with signed defects \(+9,-8\), respectively. In contrast, keeping the *signed* increment rule \(d\mapsto-2d\) forces the fourth entry to be 17, and its defect is \(73-289=-216=-6^3\). Thus continuing the observed square slope and continuing the physical signed rule are different operations, with separately calculable failures.

The same mechanism is not particular to those three integers. Suppose \(u_j=A+Br^j\) over the reals with \(B\ne0\), \(r\ne1\). Its squared readings have zero second difference at \(0,1,2\) precisely when \(2A=-B(1+r)^2\). On that locus the third alternating difference is
\[
 (1-T)^3 (u_j^2)\big|_{j=0}=B^2r(1-r)^3(1+r)^2.
\]
Thus the only simultaneous zeros are the degenerate rails \(r=0,-1\), with constant squares. This is a rigidity statement for geometric signed carries, not a claim that it proves the classical prohibition of four integer squares in AP by itself.

## 4. The four evens carry both the overload and the missing wedge

For \(E=(2,4,6,8)\), two exact readings coexist:
\[
\sum_{x\in E}1/x=25/24,\qquad
(1,-3,3,-1)\cdot(1/2,1/4,1/6,1/8)=1/8 .
\]
The first is the exponent in the [Sun mixed-power volume](../../01-canon/theorems/THM-4028-sun-two-four-six-eight-average-order-criticality.md), and comes from the slot lengths \(12,6,4,3\) on a denominator-24 board. The second is not just a numerical match: the third alternating difference of \(1/x\) along step \(h\) is \(6h^3/[x(x+h)(x+2h)(x+3h)]\). At \(x=h=2\) it is exactly the aperture missing from the dyadic triple, \(1-(1/2+1/4+1/8)=1/8\). You can fill the missing wedge by duplicating the 8 slot; inserting the mixed slot 6 instead exceeds that fit by \(1/6-1/8=1/24\). The \(2,3,6\) triple is a different exact closure, \(1/2+1/3+1/6=1\); replacing 3 by 4 and adding 8 loses two and regains three denominator-24 slots. This gives an exact arithmetic distinction between the Euclidean triple and the dyadic microcosm. It does not take a tetrahedron's reciprocal sum as a triangle-angle sum.

The digit **6** also changes the screening rule for twin-prime sandwiches: any even center not divisible by 3 has one neighboring multiple of 3, so a twin pair there must contain 3. The even centers \(2,4,8\) display respectively \(1,3\), \(3,5\), \(7,9\); only 4 succeeds. The inserted center 6 gives \(5,7\), the first successful multiple-of-six center. Hence the tetrahedron orders one low boundary case, one exceptional success, the first ordinary success, and the first post-exception dyadic failure. It is not four successes or a proof of infinitely many such sandwiches.
