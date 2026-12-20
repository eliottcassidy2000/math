# Skip links survive all graded tests in the ordinary recurrence

[Euler's variable-link calculation](https://github.com/eliottcassidy2000/math/blob/76932bd576a969ee59b3ff6cbe0b033d451d86a1/research/euler-project11-variable-links-marked-chain.md) prescribes the entire tower of marked liftable kernels using adjacent links. There is a further distinction: changing only the *nonadjacent* links can leave every one of those marked submodules unchanged but change the actual cokernel as a Laurent module. The change is visible on the named F-fixed rays.

Let A be upper triangular of size m with diagonal p, primitive first superdiagonal h_i and arbitrary higher entries g_ij. Work in the ordinary completed Laurent coefficient ring R, with R_j=R/p^j. Put L_r=im(ker(A mod p^r)→R_1^m). Then the same prefix formula holds:
```
L_r = (h̄_1···h̄_(r−1)) R_1 e_1    (1≤r≤m),   L_(m+1)=0.
```
For necessity, in a solution mod p^r each x_j is divisible by p^min(r,j−1). Prove by induction on d≤r that coordinates j≥d+1 vanish mod p^d. At level d, sweep the rows bottom-up down to row d: p x_i already vanishes mod p^d for i≥d, and the sweep has killed all strictly later coordinates other than x_(i+1). Cancel h_i, which is a nonzerodivisor mod p^d. Now write x_i=p^(i−1)y_i through index r. Dividing row i by p^i for i<r kills all nonadjacent terms mod p and gives y_i≡−h_i y_(i+1) mod p. Conversely choose x_r=p^(r−1)u with later entries zero, and solve backward for x_i by division by p in each preceding row. The divisibilities hold and the first residue is the claimed signed product. The determinant is p^m; the minor in rows 1,…,m−1 and columns 2,…,m reduces mod p to a triangular matrix with diagonal h̄_i, so the p-local list is still (0,…,0,m). This last observation also forces L_(m+1)=0.

## A named test that separates the full modules

Set all h_i=T−1. Let A_0 use no skip links, and let A_1 in size three have sole skip link g_13=1. Let C_i be the ordinary recurrence cokernel of A_i^t(F). They have identical marked L_r in the same input coordinates and identical exact-exponent layers of the preceding note. But
```
C_0[F−1] is killed by p;    C_1[F−1] is killed by p², not by p.
```

To prove this, let M_i=coker A_i over R. Since det A_i=p^m, the adjugate kills M_i by p^m and the free integral map is injective. The boundary map x↦A_i x̃/p^m identifies ker(A_i mod p^m) with M_i: lifts differ by p^m and hence change the divided image by im A_i; any class y can be lifted since p^m y is in im A_i. The [injective dual formula](https://github.com/eliottcassidy2000/math/blob/94c59cc47f6b3ed1db6c1e3f8ced0cd3419b81c8/research/project11-derived-matrix-cokernel-injective-dual.md) identifies C_i with Hom_(R_m)(M_i,E_m). Hence
```
C_i[F−1] = Hom_(Z/p^m)(M_i/(T−1)M_i, E_m[F−1]).
```
On the ray defect E_m, fixed classes are the finitely supported families of constants in Z/p^m on named rays: a fixed class has only finitely many nonzero shift discrepancies, and only finitely many more rays can be nonzero at depth zero. Conversely each finite family is fixed. Quotienting M_i by T−1 means setting T=1 in the integral matrix. For A_0 the specialized cokernel is (Z/p)^3; for A_1 it is (Z/p²)⊕Z/p by the unit entry and its coupled two-coordinate block. The fixed module has the indicated exponents, and the named-ray profile reads the whole list.

## All fixed-ray profiles under unit skip chains

More generally specialize to a matrix pI+N with N supported at offsets ≥2. To prescribe a partition λ of m whose largest part is at most ceil(m/2), arrange labels for its parts in a word of length m with adjacent labels different, each label repeated the required number of times. Such a word exists: order multiplicities decreasing, fill odd positions first and then even positions with contiguous blocks of each label in this filling order. A block crossing between parities can have physically adjacent slots only if its length is at least the number of odd positions; a first block of that length already fills the odd positions, so no later block of that length can cross. Link consecutive occurrences of each label by unit skip entries, all other skip entries zero. On specialization these are disjoint unit Jordan chains, so the named F-fixed profile is ⊕_i Z/p^(λ_i). This bound is also necessary for unit skip chains because each edge advances at least two sites. In fact for any such strictly upper N, N^ceil(m/2)=0, so p^ceil(m/2) kills the specialized cokernel.

Thus even the entire canonical lift filtration can miss extension data observed when the same matrix is restricted to a named mode. The exact missing object in this ordinary test is the linked integral presentation, not another local Smith count. No geometric or Witt comparison is claimed.
