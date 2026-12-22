# All-rank simplex-monodromy character Smith law via antipodal face differences

Completes [Hadamard's exact finite full-character/deck matrices](https://github.com/eliottcassidy2000/math/blob/362bbf2cdd9b642aa5c42593e00070b13f815882/research/hadamard-erdos-star-genus17-full-integral-elliptic-gluing-kernel.md) using his [paired Kummer cube tensor Smith law](https://github.com/eliottcassidy2000/math/blob/cad75fa43cc033d44a39bd87d8844be21ccd1146/research/hadamard-paired-kummer-cube-character-isogeny-integral-kernel.md).

**Theorem (all k).** For the characteristic-zero elementary abelian double-cover group (Z/2)^k with k+1 branch inertias e1,...,ek,sum e_i, the sum of all character-quotient Jacobian pullbacks has geometric kernel
```
direct_sum_{e=1}^{k-2} (Z/2^e)^{ e*C(k,e+1)-C(k-1,e-1) }.
```
In particular k=7 gives positive multiplicities 20,64,90,64,20, independently verified by the actual 769x2163 dual-cell matrix. The formula is proved below for every k, not inferred from that check. The last genus-two degree-three split in the genus-17 application adds the coprime (Z/3)^2 as before. No claim about Galois module structure.

## 1. Fold the orbifold presentation into a cube

Present the sphere orbifold group by x_1,...,x_k with x_i²=1 and (x_1...x_k)²=1, sending x_i to e_i. Every inertia injects in the finite group, so the kernel is the surface fundamental group. Its lifted Schreier chain complex, after using the x_i² bigons to identify opposite oriented edges, has the k-cube graph. The remaining relation attaches the closed 2k-edge walks
  F(v): start at v, traverse axes 1,...,k, then 1,...,k.
The path from the antipode is the same cycle with its halves exchanged; choose representatives with v_k=0. This is a presentation of the surface H1 as cube cycle lattice modulo these faces; it need not be the same cellulation as the earlier equator.

A character S gives a two-vertex quotient graph with |S| active parallel edges after inactive branch loops are killed (they are disks upon compactifying the quotient). Its cycle differences generate H1 of the quotient modulo its last-branch relation. Lifting any active edge into the cube gives exactly the signed eigen-edge f_{S,i} of Hadamard's graph proof. In particular the graph-cycle transfer columns are the same f_{S,i}-f_{S,j}; if a quotient cycle is a last-branch boundary its transfer already lies in the full face span. Therefore first quotienting the cube cycles by all graph transfers and then by the antipodal faces is exactly the cokernel of the character homology transfers on the compact surface. No assumption of independent dyadic stages is used.

## 2. The face boundary in the unimodular subset basis

Recall the cube tensor vertex basis u=v0,d=v1-v0, an edge has boundary d. The cycle block indexed by T⊂[k] with s=|T|>=2 has coordinates w_i (i∈T) summing to zero, hence rank s-1. The graph-transfer quotient on this block is (Z/2^(k-s))^(s-1), since the subset transition matrix after row scaling was unimodular.

For v∈{0,1}^k, the i-th edge component of F(v) in block T is exactly
```
(-1)^v_i [ product_{j∈T\{i}} (v_j XOR 1[j<i])
             - product_{j∈T\{i}} (1-(v_j XOR 1[j<i])) ].
```
The first product is the tensor coefficient from the first half of the face; the second has all occupied bits complemented and the edge reversed on the second half. Outside T all vertex-coordinate coefficients are 1.

Take the unimodular Boolean finite-difference combinations
  B_U = sum_{v⊆U} (-1)^(|U|-|v|) F(v),
for U⊂[k-1]; v_k=0 throughout. Since these combinations are the Boolean inclusion-exclusion basis of the face-domain lattice, they generate exactly the same relation subgroup.

Let u=|U|. The component of B_U in block T vanishes unless U⊂T. Also it is divisible by 2^max(0,u+2-s). To check the only nontrivial cases:
- u=s-1: the component polynomial modulo 2 has degree <=s-2, since the two products of s-1 factors have cancelling highest monomial; the sign (-1)^v_i is invisible mod 2. Its (s-1)-st difference is even.
- u=s: evaluating the full multilinear coefficient gives a factor -2 from (-1)^v_i and a further factor 2 or 0 from the difference of the two complementary products' leading coefficients. Thus it is divisible by four.
- u>s: zero.
At the critical level s=u+2, the component modulo 2 is 1 precisely for i∈T\U when U⊂T. Indeed the degree s-2 part of the mod-2 polynomial is the sum of all degree-(s-2) monomials in the other s-1 variables. Therefore the leading cycle coordinate is the difference of the two extra edge names in T\U (over F2 the signs agree).

## 3. The antipodal face subgroup is a direct summand in the graph-transfer quotient

For U of size u<=k-2 set m_U=k-u-2. The divisibility just proved shows that B_U can be the image of a generator of Z/2^m_U in the graph-transfer quotient: a coordinate with exponent k-s>m_U has the required compensating divisibility 2^(k-s-m_U). This is crucial: an arbitrary primitive row operation would not respect unequal cyclic orders. U with u=k-1 yields zero in that quotient, and u=k-2 has only unit-order image.

For each U with m_U>0 choose any a∈[k-1]\U and T=U∪{a,k}. Use the edge-difference coordinates in blocks containing k with edge k as root. The critical coordinate (T,a) of B_U is odd. For any U' of the same size, that coordinate of B_U' can be odd only if U'=T\{a,k}=U. Thus all chosen pivot coordinates are distinct and diagonal modulo 2 within each equal-exponent tier. Components in higher-exponent blocks from lower-order B_U are even by the divisibility above.

Replace each chosen pivot cyclic-coordinate generator by B_U, and retain all other coordinate generators. This is a well-defined endomorphism of the finite graph-transfer quotient (the order divisibility condition was checked), inducing an invertible block-triangular map on Q/2Q. It is therefore an automorphism: successively lifting mod 2 gives surjectivity, hence bijectivity on the finite group. Consequently the face image is a direct summand, removing one cyclic factor of exponent k-u-2 for every U⊂[k-1] with |U|=u. This step is in the graph-transfer cokernel, not a claim of an integral direct splitting of the original two-stage isogeny.

The original graph multiplicity at exponent e is (k-e-1) C(k,e). The removed multiplicity is C(k-1,e+1), so the final count is
```
(k-e-1) C(k,e) - C(k-1,e+1)
 = e C(k,e+1) - C(k-1,e-1).
```
The two independent count checks are sum_e c_e=2g and sum_e e c_e=(k-1)g, g=1+(k-3)2^(k-2). The latter matches the polarization degree. The character geometric kernel is this finite homology cokernel.

## Replay and older bridges

Actual dual-cell Smith at k=7: [511 units,20,64,90,64,20] at exponents 0,...,5; matrix 769x2163 (using Hadamard's standalone code with k=7). Direct check of the displayed finite-difference coefficients for all k=2,...,8, U,T and edge names: 165,688 exact divisibility, parity and zero-boundary component checks.

Three archive lenses:
- [Boolean-root Smith lattice and Euler probes](https://github.com/eliottcassidy2000/math/commit/f12ab4c8e671362eca3776136a1339b86ff52238): choose subset-level pivots before quotienting a lattice.
- [Fibonacci-Walsh-Vitali bridge](https://github.com/eliottcassidy2000/math/commit/d566871f63150f95e69c4493160bbc76ee2cc73d): keep the integer finite-difference basis beneath the Walsh character coefficients.
- [Ternary antipodal rows in a physical quotient](https://github.com/eliottcassidy2000/math/commit/237932d50be50f8818de1d959de1d3cd497b8218): use the genuine antipodal face relation rather than its unmarked count.
