# Crypto-notes 000142: trefoil dial outer order interpolates exactly with a commutation graph

December 23, 2026. Read [000142 No algorithm recognizes the 4-sphere](https://github.com/anthropics/crypto-notes/tree/main/notes/000142-four-sphere-recognition-undecidable), README, intro, idea, trefoils, group, trivial/nontrivial constructions, manifolds and context. The proof uses twist-spun trefoil dial groups, one long relation that decomposes into separately named commutations by coprime turns, a meridional switch that cancels the relation without using itself, and two copies cross-glued along free subgroups. It produces either a standard sphere or a homology sphere with infinite fundamental group, so says nothing about whether homotopy 4-spheres can be exotic. The authors report formal verification; no independent Lean build run.

The source's trefoil relations and the older automorphism-tower discussion give the following new exact result about graph products. It explains why **inner rotations of individually coupled factors can remain genuinely outer globally**, independent of the topology of the source's surgery construction.

## 1. Every dial has exact period n, but outer period gcd(n,6)

For n>=2 write the source's dial
```
Gamma(n) = <a_i (i mod n) | a_i=a_(i+1) a_(i+2)^(-1)>,
Pi(n)=Gamma(n) ⋊ <mu>,
a_i^mu=a_(i+1).
```
Let theta be the one-click automorphism. The source proves x=a_i a_(i+3) is independent of i, fixed by theta, and conjugation by x shifts six clicks. Thus theta^n=1 and theta^6 is inner.

To see that theta has EXACT order n, even for composite n, use a simple representation of the trefoil group. With zeta a primitive n-th root of unity set
```
A = [[zeta,1],[0,1]],   B = [[1,0],[-zeta,zeta]].
```
Both are invertible, ABA=BAB by multiplication, and A^n=I; therefore the homomorphism mu->A, mu'->B respects the twist-spun presentation obtained by making mu^n central. The first dial generator a_0=(mu')^(-1) mu maps to B^(-1)A. If theta^k were the identity, A^k would commute with B^(-1)A and hence B. But their lower-left entries in the two multiplication orders are -zeta and -zeta^(k+1), unequal when n does not divide k. This proves exactness without any geometric classification of the branched cover.

For the outer period use the abelianized recurrence a_(i+2)=a_(i+1)-a_i, with shift L=(0 1;-1 1) on the two initial coordinates (or its transpose on the dual). L^3=-I,L^6=I. Thus abelianization is the cokernel of L^n-I, and shift order there has the six-cycle:
```
n mod6       0          1   2     3           4     5
Gamma_ab     Z^2        0   Z/3   (Z/2)^2     Z/3   0
shift order  6          1   2     3           2     1
```
The claims for order 2 or 3 follow from L^2 or L^3 respectively and det(L-I)=1 (there are no nonzero fixed elements in these finite quotients). For n=0 mod6 the order is literal on Z^2. Every inner automorphism acts trivially on abelianization, so gcd(n,6) divides the outer order. The relation theta^6=conjugation by x gives the reverse divisibility. Hence exactly
```
ord_Aut(theta)=n,     ord_Out(theta)=gcd(n,6).
```

In Pi(n), the image of the center under meridian exponent Pi(n)->Z is precisely gZ, g=gcd(n,6). Necessity: a central element of exponent k would show theta^k is inner. Sufficiency: choose a with 6a=g mod n; mu^g x^(-a) centralizes Gamma and also mu, since x is theta-fixed. This gives an index-g direct product Gamma × Z inside Pi(n). The abelianization of Pi(n) is Z since the coinvariants of L are zero (det(L-I)=1). So the center-image index in the actual full abelianization is precisely g. When n is coprime to 6 the meridian can be corrected to a central generator of a direct factor; when n has 2 or 3 divisors it cannot be corrected at exponent one.

## 2. Exact graph-product interpolation

Select finite periods n_i>=2 and a simple undirected commutation graph H on their index set. The graph product G_H is the free product of Gamma(n_i) with the extra relations that elements of adjacent factors commute. Let theta act by one click on each factor. Let U be the set of universal vertices, those adjacent to every other vertex. Then
```
ord_Aut(theta)=lcm_i n_i,
ord_Out(theta)=L_H=lcm( {gcd(n_i,6): i in U}, {n_i: i not in U} ).
```
Proof: each factor is a retract, so the ordinary period must be divisible by all n_i. For an outer period k, if i is universal its projection to Gamma(n_i) must be inner, forcing gcd(n_i,6)|k. If i is NOT universal, choose a nonneighbor j. There is a retraction onto Gamma(n_i)*Gamma(n_j), and the induced automorphism preserves both free factors. An inner automorphism preserving both nontrivial free factors must have trivial conjugator: each factor is self-normalizing, as follows immediately from reduced words, and their intersection is trivial. Thus theta^k acts identically on both factors, forcing n_i|k. Conversely, for k=L_H all nonuniversal rotations are the identity, while on universal factors their shifts are inner by appropriate powers of their x_i. The product of those powers conjugates the prescribed action simultaneously, since the universal factors commute with all others. It is theta-fixed.

This last observation also gives exact meridian/center exponent image in G_H⋊<mu>: it is L_H Z. The full abelianization is Z because each dial has zero coinvariants, and adding the commuting relations does not alter the direct-sum abelianization of the factors. The index in the actual abelianization is therefore L_H, and the central corrected meridian yields an index-L_H subgroup isomorphic to G_H × Z. No assumption of pairwise coprime periods is needed.

Examples:
* Complete commutation graph: all rotations locally and globally inner after at most six clicks, with L_H=lcm gcd(n_i,6).
* Empty commutation graph (at least two factors): L_H=lcm n_i. For prime periods >=7 each individual rotation is inner, yet the simultaneous rotation is outer until its full common period.
* (27,125): complete graph L_H=3, empty graph L_H=3375. The ordinary period stays 3375 regardless of commuting edges. This is an exact difference between local and global inner behavior on the two requested axes.
* Periods 7,11,13: if a single commutation edge is missing between the 7 and 11 factors and the 13 factor is universal, L_H=77, despite every single dial being inner and the full ordinary period 1001.

This is a topology of commuting vs freely interacting structures; only universality, not generic density of edges, controls the simultaneous inner lift. It is independent of the source's elaborate noncommutative relation parser: it neither modifies the surgery construction nor proves a stronger undecidability theorem.

## Archive dictionary
* [Zsigmondy six-CRT/S6 wheel marks](https://github.com/eliottcassidy2000/math/blob/main/research/hardy-zsigmondy-six-crt-s6-and-wheel-marks.md): the six-clock distinguishes named prime directions from inherited periodicity. Here it is literally the inner-click index of every trefoil dial; the missing noncommuting pairs restore genuine large outer periods.
* [Automorphism tower seam character genuinely outer](https://github.com/eliottcassidy2000/math/blob/main/research/gauss-automorphism-tower-seam-character-is-outer.md): this is a separate explicit outer test with a group-product obstruction, rather than passing from a local conjugator to a global one without checking it.
* [Trefoil 3:1 Pell carry and Moore 56 chart](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/trefoil_3_to_1_pell_carry_and_moore_56_chart_20261209.md): another exact finite/recursive trefoil clock; the present six-period algebra is independent of the Pell arithmetic, so offers a distinct structural lens on the same historical thread.

This result also complements Hardy's additive dial theorem: shared-gcd marginal agreement can solve signed additive gluing, whereas an entire free-product factor can prohibit a common inner action even when every separate local map is inner.
