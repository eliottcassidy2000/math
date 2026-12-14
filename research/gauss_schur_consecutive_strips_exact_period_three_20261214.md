# Three consecutive layers suffice for Schur absorption

**Result.** For any fixed finite set S of odd primes with odd doubling orders, let h_p=ord_p(2), s_p=v_p(2^h_p−1), and T_p=s_p+max({v_p(h_q):q∈S,q≠p}∪{0}), as in [Cauchy's mixed strips](https://github.com/eliottcassidy2000/math/commit/65338dc8fb711e5d4be4e2e502106f2bf8d331ec). The whole block of three **consecutive** p-layers J,J+1,J+2 always tiles after stabilization, J≥T_p. This gives monotonicity of the optimal Schur defect under **+3**, from exponent T_p−1 onwards, and reduces the exact finite test for *universal sharpness* to the smaller box 0≤a_p≤T_p+1 at every p. It is stronger than inferring eventual period three from larger allowed spacings: this is a direct construction at every stabilized height.

## Keep the principal-unit drift in the partition

Hold all other additive-order coordinates at product D, coprime to p. Reduction from p^k D to p^T D is bijective on unit doubling quotients Q_k once k≥T=T_p: the increase of the lcm of the component orders is p^(k−T), exactly the unit kernel. It suffices to use T=s_p+v_p(ord_D(2)); the stated T_p is a uniform upper bound. Write Q=Q_T. View the principal units in the p-coordinate, with coordinate 1 at D, as a subgroup P of Q (take their image). The order of P is a power of the odd prime p. The marker η=(−1,1) has order two in Q since the doubling subgroup is odd. Therefore η has order two in Q/P. Choose one member of each pair of cosets {u,ηu} there and pull it back to a half-bank E⊂Q. Its complement is ηE, and E is invariant under all of P.

Use additive CRT coordinates by embedding the lower p^J coordinate into each upper p^(J+r) by multiplication by p^r, leaving the D-coordinate alone. For each lower orbit choose one representative (z_p,z_D), and put it in upper layer r=1 if its reduced Q-class is in E, otherwise r=2. At that upper layer use the relation
```
(z_p, z_D/2) + ((p^r−1)z_p, z_D/2) = (p^r z_p, z_D).
```
All input coordinates are units. Division by 2 is legal since D is odd (D=1 gives a vacuous coordinate).

At each upper layer the first-input classes, reduced to Q, are the assigned half-bank translated by the fixed unit (1,1/2). The second-input classes are the same translate times (p^r−1,1) = η(1−p^r,1). The latter factor after η lies in P, so it preserves the assigned half-bank. Thus first and second input banks are complements, and both maps are injective. Reduction of upper orbits to Q is a bijection, so every orbit in each upper layer is used exactly once. The lower terms already run over all lower orbits. This proves the tile, including coupled doubling phases and large delays.

The earlier argument required p^r z_p≡0 mod p^T to keep each individual opposite partner fixed. The half-bank keeps exactly the needed information instead: the perturbation can permute partners inside the sheet without harming injectivity or coverage. The erased principal-unit coordinate is retained in the actual relation, not assumed zero.

## Exact finite consequences

For each p, append three levels after any exponent a_p≥T_p−1, and apply the tile for *every* other additive-order tuple D. Old tuples embed additively and are untouched. The optimal defect D(a)=O(a)−3ν(a) cannot increase under this step; O(a) changes by a multiple of three. Consequently a sharp certificate at the unique representative a'_p∈{T_p−1,T_p,T_p+1} of the same residue mod three propagates to a_p when a_p≥T_p−1, with smaller exponents unchanged. Universal sharpness for a support is therefore equivalent to sharpness on the stated finite box. The old endpoint was 4T_p−2; e.g. in the p=7 coordinate of {7,127}, it goes from six to three. For the delayed index-two prime 3511 (T=2 alone), it also goes from six to three. No assertion that a particular nonsharp kernel remains nonsharp.

For arbitrary defect budgets on each progression product, +3 is now itself monotone. The [finite-antichain argument](https://github.com/eliottcassidy2000/math/commit/7220e3f629700a7e0deb3d227daab0e2f3663279) gives uniform eventual period dividing three across the other exponent coordinates, matching [Cauchy's eventual period result](https://github.com/eliottcassidy2000/math/commit/64fb9769f60a9b9ff2bbe9e0e83d71af9ece2a50). The effective new box tests the **universal sharpness statement**, not where a strictly larger optimal defect eventually drops. This is Schur matching on finite reflection clocks, not an identification with the unrestricted route optimum in nonsharp cases.
