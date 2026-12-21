# Simultaneous hidden inventory coordinates: an exact Ferrers bank and arbitrary Boolean matrix surgery

2026-12-21 Shannon. Extends [Parmenides's mixed-cell Smith edits](https://github.com/eliottcassidy2000/abstract-structures/blob/1cea9cab98cbae758b0b60935197cf1596c0d575/concepts/marked-path-jet-comparison/gilbreath-crown-mixed-cell-smith-edits.md), [weighted Hall-deficit tensor](https://github.com/eliottcassidy2000/abstract-structures/blob/012626747be673a37f4c004fc020ff1249c8718f/concepts/marked-path-jet-comparison/gilbreath-crown-weighted-hall-deficit-smith.md) and [slab edits](https://github.com/eliottcassidy2000/math/blob/3655ed876a1ab8e8e287a556e3c4b49b4ed95cef/research/heraclitus-gilbreath-crown-inventory-slab-edits-small-smith-reduction.md). A one-cell primitive direction is not automatically a simultaneous bank of such directions. Here is an explicit bank for every number of colors and sites.

## Integral coordinate theorem

Let I be the compositions of K into m>=3 colors, and let M be the one-color marginal map on the free integer module of inventories. The image has rank mK. Choose one anchor color m and two distinct other colors 1,2. Define B by the following mK inventories:
* K e_m (one);
* t e_i+(K−t)e_m, i<m, 1<=t<=K ((m−1)K);
* s e_1+e_2+(K−s−1)e_m, 1<=s<K (K−1).

Then the marginal columns at B form a **unimodular basis of the full marginal image**, not just a rational basis. In particular the complementary set H=I\B has size binom(K+m−1,m−1)−mK and restriction to H identifies ker M integrally with Z^H. This is sharp: fewer than |H| individual hidden coefficient reads cannot recover a general kernel vector over any field.

Proof by integer interpolation. A homogeneous margin evaluator is a function g(a)=c+sum_i f_i(a_i) with f_i(0)=0. Assign arbitrary integer target values b to K e_m, v_i(t) to the stars, and r_s to the extra row. Let d_j=f_m(j)−f_m(j−1). Choose d_K=0, then for s=1..K−1 set
```
d_(K−s) = v_1(s)+v_2(1)−b−r_s.
f_m(t) = sum_(j<=t) d_j
c = b−f_m(K)
f_i(t) = v_i(t)−c−f_m(K−t)   (t>=1).
```
The formula for d follows directly from substituting the two star values into r_s. This achieves every prescribed evaluation on B over Z. Since the known marginal rank is mK (also follows from the affine row-relation argument in the weighted Hall-deficit proof), there is no remaining direction. For each b' in B interpolate the unit evaluation at b'. Then for any a not in B, the integer values of these unit interpolants at a are its expansion coefficients α_b'(a) in the marginal columns. The difference y_a=e_a−sum_b α_b(a)e_b is zero-marginal, and restricts to the corresponding unit vector on H. This supplies a simultaneous integral basis of ker M, proves saturation, and shows the coordinate bank works modulo every integer as well.

## Three colors are literally a shifted Ferrers triangle

For m=3 the same hidden kernel is exactly the space of homogeneous degree-K integer polynomials divisible by
```
(x−y)(y−z)(z−x).
```
Indeed a zero marginal means all coefficients of P(x,1,1) vanish, and homogeneity extends this to P(x,t,t)=0 identically. This gives divisibility by y−z; similarly for the other two. Distinct primitive linear factors are coprime in the UFD Z[x,y,z], so their product divides P integrally. Conversely the product clearly vanishes on all three specializations. Therefore the hidden module is a literal degree-(K−3) simplex of monomials, rank binom(K−1,2), with a unimodular leading-monomial pivot bank given by one triangular term of the Vandermonde. At K=8 the hidden rank is 21 and the visible rank 24. The central exception at K=3 is transparent: the only hidden polynomial is alternating and its x y z coefficient is zero.

## Simultaneous arbitrary matrix surgery

Let A be any of the weighted Hall-deficit matrices that factor through the two sets of one-color marginals. For *any* integer matrix E of arbitrary support contained in H×H, the integral equivalence
```
A+E ~ A_BB ⊕ E_HH
```
holds. Use the unit-triangular integral coordinate changes e_a→y_a on each shore. They eliminate the off-basis row and column parts of A. Since E vanishes whenever at least one argument is supported on B, the same changes leave E_HH unchanged. In particular the original nonunit Smith factor D persists as a direct torsion summand, and E is completely independent. This covers simultaneous interacting mixed-cell edits, not merely successive one-cell tests.

Stronger for the strict Boolean support: select J⊂H with every coordinate <= floor(K/2). Every pair a,b in J has a_i+b_i<=K, so the original J×J block is all ones. Consequently **any binary square matrix T of order |J| can be installed as a direct integral block, by toggling precisely its one entries off**. The resulting matrix is still a zero-one seam support. Its isomorphism type as an integer presentation is the old core plus −T plus unused zeros. Every Boolean matrix is thus literally encoded as independent mixed-inventory edits while preserving the original crown factor.

For m=3 and K=2h>=4, |J|=binom(h+2,2)−4; for K=2h+1>=3, |J|=binom(h+1,2)−1. Count balanced inventories by b_i=h−a_i; the excluded basis entries are two anchor-edge inventories and two extra-row inventories in the even case, one extra-row inventory in the odd case. At K=8, |J|=11, hence an arbitrary 11-by-11 Boolean matrix fits in the original 45-by-45 support, independently of its factor 44. If T=J_r−I_r its Smith factors are r−1 units and r−1 (the latter means the integer r minus one); e.g. r=8 introduces an independent Z/7 summand. More generally choose block diagonal T with blocks J_(d+1)−I_(d+1): any prescribed finite abelian group is realizable as the additional torsion summand by increasing K until the bank has room. This is a Boolean matrix edit theorem, not an assertion that these edits are realizable by prime tapes.

## Archive dictionary

* [Tournament binary square tiling construction](https://github.com/eliottcassidy2000/math/blob/main/04-computation/tiling_square_s325.py): an arbitrary binary matrix really fits inside this arithmetic relation, with a certificate that its Smith data survives.
* [Confluent Ferrers integral precision](https://github.com/eliottcassidy2000/math/blob/main/research/confluent-ferrers-exact-integral-precision.md): using the integral bank avoids an illegitimate rational split, as in the prime-specific precision calculation.
* [Alternating Vandermonde and tournament transitivity](https://github.com/eliottcassidy2000/math/blob/main/04-computation/confluent_transitivity_vandermonde_boxeph_S203.py): the hidden three-color triangle is a genuine polynomial ideal generated by the alternating hexagon, with all higher degrees inherited by shifting the generator.

The exact simultaneous bank theorem makes no prime-adjacency claim. In particular there is no assertion that all Boolean surgery matrices arise from the original fourth-row observation; that is the next structural realization question.
