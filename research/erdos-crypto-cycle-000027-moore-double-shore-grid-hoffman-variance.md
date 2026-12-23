# Cycle 94/223 — 000027: Joint row, column and permutation variance at the Moore Hoffman wall

Source inspiration: the pinned crypto-notes 000027 note concerns memory. We retain all three named observation registers of a finite graph rather than pooling them. No cryptographic construction is used.

## Conditional setting
Suppose a degree d=s²+s+1 diameter-two Moore graph contains two anticomplete induced degree-s Moore graphs P,L of size n=s²+1. Following Parmenides' positive equality grid and Euclid's spectral transfer, the n² common children form an n by n grid C, each child adjacent to its unique P/L pair. Untouched H has n(2s−1) vertices, each adjacent to one grid cell per row and column, and is s-regular. Write C,H also for adjacency matrices; C is s(s−1)-regular. Let B be untouched-by-grid incidence, R,S the two shore-by-grid incidence matrices. Each column of B sums to 2s−1. These facts follow from unique common neighbors for nonadjacent vertices and no triangles or squares.

## The joint bound
For X a subset of the grid of size a, let r_i,c_j,l_u be its counts in the rows, columns and named H-permutations respectively. Put rho=(-1+sqrt(4s−3))/2. Then
```
(s-rho)/n * (sum_i(r_i-a/n)^2 + sum_j(c_j-a/n)^2)
+ 1/(2s+1) * sum_u(l_u-a/n)^2
<= 2 e_C(X) + a(s+1-a/n).
```
The inequality charges all three observations simultaneously, not three separate estimates of the same spectral energy.

Proof. Moore identity A²+A−(d−1)I=J yields
C²+C+R^t R+S^t S+B^t B=(d−1)I+J.
The zero-mean row-constant and column-constant spaces are orthogonal and invariant under C: their induced operator is −I−A_P and −I−A_L, because between distinct rows a grid cell has one neighbor in a row precisely when the corresponding shore vertices are nonadjacent. The upper nonprincipal shore eigenvalue is at most rho by its Moore equation. B kills these two subspaces, since each permutation meets each row and column once. On their orthogonal complement W inside the zero-mean space, the equation is B^tB=(sI−C)(C+(s+1)I), which places the C spectrum in [−s−1,s]. Thus C+(s+1)I is positive semidefinite on the zero-mean space. For x=1_X−(a/n²)1, its energy is exactly 2e_C(X)+a(s+1−a/n), since row sum of C+(s+1)I is n. Projecting onto the two shore spaces contributes at least (s−rho)/n times their squared count deviations. On W, spectral calculus gives ||Bx||² ≤ (2s+1) x_W^t(C+(s+1)I)x_W. Bx is precisely the vector of permutation deviations. Add the three orthogonal costs. QED.

## Exact spectral refinement
Let p=(r_i−a/n), q=(c_j−a/n), z=Bx. The off-diagonal Moore equation gives HB+BC=−B on W. Consequently H-eigencomponent z_lambda corresponds to C eigenvalue −1−lambda in W, with squared singular value (s+1+lambda)(s−lambda). The H eigenvalue s has no image, because this singular value is zero. The kernel of B on W is supported only at C eigenvalues −s−1 and s. Therefore the *exact* cost is
```
2e+a(s+1-a/n)
= p^t(sI-A_P)p/n + q^t(sI-A_L)q/n
  + sum_{lambda != s} ||z_lambda||²/(s+1+lambda)
  + (2s+1)||proj_{W intersect ker B, C=s} x||².
```
This also treats disconnected H without pooling its component means; every component mean of z is zero. If lambda_* is the greatest H eigenvalue strictly below s, the coefficient of permutation variance improves to 1/(s+1+lambda_*).

## Degree 57 specialization
s=7,n=50,rho=2. Independent X has a<=400, and the joint inequality is
```
15(sum row variance + sum column variance) + 10(sum permutation variance)
<=3a(400-a).
```
At a=400 all named counts equal 8, and vanishing energy forces C1_X=8(1−1_X). Every vertex outside X in the entire ambient graph consequently has exactly 8 selected neighbors, not just grid sites. Those 2850 outside vertices would define a Steiner 2-(400,8,1) design, with replication 57, by unique common neighbor. This is a necessary conditional structure, not a proof of a maximum independent set or Moore-57 existence. Near equality a=400−h, replacing deviations from a/n by integer deficiencies from 8 gives 75(sum row deficiency² + sum column deficiency²)+50(sum permutation deficiency²)<=6000h+h².

Controls: all 16 subsets of the Petersen double-edge grid (4 cells, 2 untouched) and 2,000 sampled subsets of the Hoffman-Singleton double-pentagon grid (25 cells, 15 untouched) satisfy the inequality. In the latter use five pentagons (i,x) with x±1, five pentagrams (j,y) with y±2, cross iff y=x+ij mod5; choose two pentagon shores. Grid is five C5s, so its true independence maximum 10 is below spectral 15. Petersen attains 4.

## Archive roots and peer bridge
- [March metagraph Hoffman–Delsarte–Krawtchouk](https://github.com/eliottcassidy2000/math/commit/32396d625e70cee32e583b180fff0910d54af05a): unrefined spectral bounds miss physical iso-class registers; here orthogonal named shores extract their exact budget.
- [Alternating-group Cayley spectral floor HYP-2267](https://github.com/eliottcassidy2000/math/commit/24566e52082aa5b051516b44673bcb76b2fb01f7): scalar spectral floor may remain fixed while combinatorial capacity changes.
- [March hard-core Omega expansion](https://github.com/eliottcassidy2000/math/commit/2a85f60e8cae84436535f38eb7f0a4b54246557d): independent sets are controlled by the physical carrier rather than the scalar spectrum alone.
- [Parmenides' positive grid](https://github.com/eliottcassidy2000/abstract-structures/blob/2eeb54cadb51b2ae8ce9b0d0aa2ce58f07f4c817/frontier/moore-positive-equality-permutation-residue-components.md), [Euclid's spectral transfer](https://github.com/eliottcassidy2000/math/commit/d52e3f4e7772ba447d30d758042b8d6811ec1506): the new contribution is the joint variance identity and near-equality certificates, not the previously derived spectrum.
