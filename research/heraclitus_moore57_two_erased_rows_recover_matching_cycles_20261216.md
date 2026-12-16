# Two erased Moore rows: exact 3- and 5-primary compression by matching cycles

The two-row spectral identity below was independently obtained in parallel in [this proof](https://github.com/eliottcassidy2000/math/blob/84ecec1596886e9581da1d5454320298ef635c70/research/moore57-two-deleted-rows-marked-resolvent-cycle-type.md); it is the baseline for the separate local Smith calculation here.

Assume a degree-57 diameter-two Moore graph exists. In the [56×56 edge-rooted grid](https://github.com/eliottcassidy2000/math/blob/965b89aa4c6c0a3ce97db39319bbb6ffe21c517f/05-knowledge/results/moore_fixed_order_spectra_20261124/EDGE-ROOTED-GRID-AND-NATIVE-WINDOW.md), choose any pair of rows. Identify their 56 cells using the common column labels and let P be the direct matching permutation. Let D be adjacency on the 3,024 cells left after erasing both rows. Then
`det(zI−D)=(z−53)(z+1)^53(z−7)^1507(z+8)^1298 · det_{1^⊥}(((z+1)^3−3(z+1))I+P+P⁻¹).`
The remaining spectrum therefore determines the exact cycle lengths of the matching even though **none of its edges are present**. This is a necessary completion screen, not an existence or nonexistence proof.

## Two-row Schur calculation

Write B for grid adjacency, Q=z²+z−56, t=z+1. The known [edge-grid resolvent](https://github.com/eliottcassidy2000/math/blob/965b89aa4c6c0a3ce97db39319bbb6ffe21c517f/05-knowledge/results/littlewood_moore_grid_cubic_spectral_compression_20261212.md) is
`(zI−B)⁻¹=Q⁻¹[(z+1)I+B−(R+C)/(z+1)+(z−1)J/((z+1)(z−55))]`,
with same-row and same-column matrices R,C including their diagonals. Jacobi complementation multiplies the determinant of its two-row principal block by det(zI−B). Decompose each erased row into its column-constant line and its 55-dimensional column contrasts.

On the two constant lines, the block is the corresponding principal block of the resolvent of J₅₆−I on all row-constant functions. Its eigenvalues are 1/t and (t−54)/(t(t−56)), so its determinant is (z−53)/(t²(z−55)). On the contrasts the diagonal block, before Q⁻¹, is (t−1/t)I and the off-diagonal blocks are P−I/t and P⁻¹−I/t. They commute, so taking the two-by-two block determinant gives `t^(−55) det_{1^⊥}((t³−3t)I+P+P⁻¹)`, prior to multiplication by Q^(−110). Insert the grid spectrum (55, −1, 7, −8) with multiplicities (1,110,1617,1408) and cancel exactly. The factor z−53 is also the expected remaining regular degree.

To invert the test, divide by the fixed factors. The residual polynomial must be a degree-55 polynomial in y=t³−3t, and substitution is injective. Add the missing constant direction, corresponding to eigenvalue +2 of P+P⁻¹. The unordered inverse pairs of roots of u²−xu+1 recover the spectrum of P from each x in P+P⁻¹. At u≠±1, u and u⁻¹ have equal multiplicities; at ±1 no split is needed. The number of cycles of length l is then recovered by Möbius inversion from tr(P^j). Thus a candidate exterior inconsistency can be detected without guessing or comparing the erased column labels. A permutation with fixed points would be inadmissible for the original pair; because its cycle type is determined, that is detectable as well.

## Exact local read at the spectral collision primes

There is a separate integral diagnostic on the two erased rows. Multiply the 7-eigenspace projector by 120 and compress its form to column contrasts. At p=3 or 5, the lattice of column contrasts has a unit-determinant form because 56 is a unit. The resulting block, with identical Smith factors whether represented as a form or in the natural contrast endomorphism, is the restriction of
`K=[[63I,8P−I],[8P⁻¹−I,63I]]`.
This follows directly from the [known projector](https://github.com/eliottcassidy2000/math/blob/965b89aa4c6c0a3ce97db39319bbb6ffe21c517f/05-knowledge/results/moore_fixed_order_spectra_20261124/EDGE-ROOTED-GRID-AND-NATIVE-WINDOW.md), keeping the column marker when compressing. For a cycle of P of length l it has 2l−2 unit slots plus the two Smith valuations below. For the final contrast restriction subtract the independent constant-pair contribution: (0,0) at 3 and (0,1) at 5.

- At **3**, odd l gives (0,0), and even l gives (2+v₃(l),3+v₃(l)).
- At **5**, every l gives (v₅(l),1+v₅(l)).

To see this without a large minor computation, write the cycle equations with indices modulo l. Solve (u_j=8u_{j-1}+63v_j) and (v_{j+1}=v_j/8−63u_j/8). The units 8 and 1 let us eliminate all but two equations and two variables, whose residual block is T^l−I with `T=[[8,63],[−63,−496]]`. Its determinant is 1 and trace −488. At 3, −T is I modulo 9. Its geometric sum through exponent l−1, divided by l, is integral and is I modulo 3, by the binomial expansion and v₃(binomial(l,j+1)/l)≥−v₃(j+1). Thus even l adds v₃(l) to both slots of T+I. That matrix has minimal entry valuation 2 and determinant −486 of valuation 5. For odd l, T^l−I is already invertible modulo 3.

At 5 let V=T−I. Then V²=−490T, so V^j is divisible by 5^floor(j/2). In the same normalized geometric sum the terms of indices j≥2 vanish modulo 5, since floor(j/2)−v₅(j+1)≥1. Its reduction is I+(l−1)V/2 and is invertible because V²=0 modulo 5. Hence both slots gain v₅(l); V has one unit entry and determinant 490 of valuation 1. The p-adic profile is much coarser than the full matching cycle type, and concerns a **compressed projector**, not the cokernel of the remaining adjacency matrix.

## Exact controls and scope

The degree-7 Hoffman–Singleton grid fulfills the same rational determinant identity with s=6, forward eigenvalues 2 and −3, and the obvious degree adjustment. An independent Bareiss replay tested all 15 pairs for each of two distinguished root edges, at three integer arguments (90 exact determinant tests); all 30 pair permutations in those checks had cycle type 2+2+2. Separately 112 exact integer tests of T^l−I verified the two closed Smith formulas for every l=1,…,56. Neither control checks a 57-regular completion. Compare [Less is Moore](https://arxiv.org/abs/2610.04815) for current matching-search scope.
