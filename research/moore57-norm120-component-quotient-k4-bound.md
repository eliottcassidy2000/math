# Norm 120: the component quotient bounds K₄ components by seven

If a degree-57 Moore graph has an integral −8 word of squared norm 120, each of its two cubic deficiency graphs has at most **seven** K₄ components. This improves [Euler's ambient clique ledger](https://github.com/eliottcassidy2000/math/blob/dc2106ed34a73aa8d224795cb9227c8668204104/research/moore57-norm120-cubic-deficiency-clique-ledger.md) to **249≤n₀≤280** for outside vertices with no support contact. This is a conditional obstruction on that support type, not a proof of Moore-57 nonexistence.

## The exact component quotient

Use the [radius-two support analysis](https://github.com/eliottcassidy2000/math/blob/157a28fb667afc2447937d5f3553da7fb3d2754b/research/moore57-minus-eight-second-support-determinant-gap.md). Write W for the 60×60 binary cross-incidence matrix of the induced 8-regular support, and R,S for the cubic deficiency graphs. Then WWᵀ=7I+J−R, WᵀW=7I+J−S; these are positive definite, and RW=WS by associativity and the constant row/column sums. In particular R,S have the same number of components (multiplicity of eigenvalue 3). The all-K₄ configuration on either shore is excluded by the determinant argument already in Euler's ledger.

Let A_i,B_j be the components, of orders a_i,b_j. Because W commutes across the two cubic adjacency matrices, W(1_{B_j}) is constant on each component A_i: the λ=3 eigenspace is exactly the component-constant space. Similarly for Wᵀ. The A_i×B_j block therefore has common row sum k_ij and column sum l_ij, with a_i k_ij=b_j l_ij. On the first shore,
```
Σ_j k_ij = 8,
Σ_j k_ij k_hj / b_j = 1 + (4/a_i)[i=h].
```
For the second identity, pair 1_{A_i} and 1_{A_h} through WWᵀ, then use l_ij=a_i k_ij/b_j. A K₄ component on either shore has no two members with a common support neighbor. In particular k_ij∈{0,1} whenever B_j is K₄, and l_ij∈{0,1} whenever A_i is K₄.

## The large-component filter

Let c_B count K₄ components on the second shore, and let s_B=60−4c_B be its non-K₄ population. In one first-shore row put t=Σ_{B_j=K₄}k_ij, the number of K₄ columns used. The norm equation and weighted Cauchy–Schwarz give
```
1+4/a_i ≥ t/4+(8−t)^2/s_B ≥ 2−s_B/64,
hence a_i(1+c_B) ≤ 64.
```
Both shores have a non-K₄ component of size at least six, so c_B≤9. If c_B≥8, each first-shore non-K₄ component has size six (components are even and have size ≤7).

A size-six component cannot meet any other-shore non-K₄ component of size b not divisible by six. Such b is even and not divisible by three, so any nonzero k is divisible by b/ gcd(6,b)=b/2, contributing at least b/4≥2 to a row norm equal to 5/3. A component of that excluded size would then receive at most one neighbor per first-shore K₄ component at each of its vertices; hence it is impossible if c_A≤7.

If both c_A,c_B≥8, each non-K₄ size on both sides must be six, forcing c_A=c_B=9 by divisibility of the residual orders. A K₄ row cannot meet a six-component: its column sum is 0 or 1 and k=6l/4 must be integral. Thus the K₄ and six-component blocks separate in W, contradicting the off-diagonal 1 in the quotient Gram. We may therefore take c_A≤7. If c_B=8, the residual second-shore order 28 cannot be partitioned into multiples of six, so only c_B=9 remains.

## Eliminate the three quotient types at nine

All A residual components have size six, so c_A∈{0,3,6}. Equality of the total number of components forces respectively one, two, or three residual components on the second shore, all of size a multiple of six and total order 24.

* **c_A=0:** the lone residual B-component has order 24. For every A-component the row sum u into it is divisible by four. The norm equation is (8−u)/4+u²/24=5/3, so u=4. Each of the ten A-components contributes l=1 to each vertex of the 24-component, exceeding support degree eight.
* **c_A=3:** the two residual B-components are 12,12: the alternative 6,18 violates the opposite bound b_j(1+c_A)≤64. A six-row's entries u,v into them are even. Its norm gives (u²−3u)+(v²−3v)=−4, so u=v=2. Two distinct six-rows now receive 2/3 of their mutual inner product from the two 12-components, and the rest is an integer multiple of 1/4 from their K₄ components. This cannot equal 1.
* **c_A=6:** all second-shore components have order ≤64/7, so the three residual components, each a multiple of six, would total 18 rather than 24.

Thus c_B≤7, and symmetrically c_A≤7. Each selected four-contact vertex in the outside clique ledger resolves a different K₄ component on each shore, so n₄≤7. The selected triangles and K₄ are vertex-disjoint, giving 3n₃+4n₄≤60. Therefore n₃+3n₄≤31 and n₀=280−n₃−3n₄≥249.

**Archive transfers.** The [marked nine-clock arithmetic shores](https://github.com/eliottcassidy2000/math/commit/761dcd18071dcf0cdeb1c4809dc62b4a56c10f93) preserve cross-incidence rather than replacing it with aggregate color counts; here the rectangular row and column sums are simultaneously retained. [The 42-cut Keller coordinate audit](https://github.com/eliottcassidy2000/math/commit/4b68a50214ee6b4d0f3d66e246b86db860ae0e59) separates true integral coordinates from a rational comparison; the obstruction in the 12,12 case is precisely thirds against quarters. [The induced-spectral Moore coloring ledger](https://github.com/eliottcassidy2000/math/blob/d26e0e4fbad2e05b6a97ba48f641859f459fb1b0/research/moore57-perfect-coloring-pentagon-ledger-and-spectral-pairing.md) keeps spectra paired through an intertwiner; here the λ=3 pairing gives an exact equality of component counts before the additional integer tests.
