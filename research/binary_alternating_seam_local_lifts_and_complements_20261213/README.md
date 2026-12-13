# Exactly 64 local lifts, but at most two disjoint complements, for the alternating rank-seven seam

For X=Y=F_(2^e) use the classical alternating graph family
`S_a = {(x,a x²+a² x): x∈X}`.
The lifted graph in X⊕Y⊕F₂ uses a linear last coordinate ℓ_a(x). We distinguish two separate feasibility conditions: all lifted small graphs are mutually disjoint outside zero, and there are enough compatible large graphs to cover their complement. The projected intersection at a≠b has x-coordinate a+b, so this is the additive-address case of [Hadamard's tournament and Gram test](https://github.com/eliottcassidy2000/math/blob/62ad8693ff075c87f6666baf332a8b9e1f9ed8cd/research/binary_seam_tournament_lift_and_additive_address_rank_bound.md). It is a binary dimensional dual hyperoval in the usual terminology, as in [Dempwolff's work on split dual hyperovals](https://hrcak.srce.hr/index.php/en/clanak/450593).

**Result.** The local lift count for e=1,2,3 is respectively 2, 8, 64 (with coordinate labels fixed), and there is no local lift for e≥4. For e=3 the projected family admits exactly 22 individual three-dimensional complements, but at most two pairwise-disjoint ones. There are exactly 56 pairs and no triples. A binary rank-seven mixed optimum would require five, so this family is ruled out even though every local lift equation can be satisfied. The argument is for this family, not all dual hyperovals.

## The local lift system is a torsor

The equations are (ℓ_a+ℓ_b)(a+b)=1 for distinct a,b. Any homogeneous solution h can be translated by h_0 so that h_0=0. The equations against 0 say h_a(a)=0. Expanding the other equations now gives h_a(b)=h_b(a). Since each h_a already is linear in b, symmetry implies linearity in a as well. The free choices are one common linear functional and one alternating bilinear form. Thus the solution count, when nonempty, is 2^(e(e+1)/2).

For e=1 use ℓ_0=0 and ℓ_1(1)=1. For e=2 write vectors as the two-bit values 0,1,2,3 and take the masks [0,3,2,1], reading a mask by binary dot product. For e=3 take ℓ_0=0 and ℓ_a(x)=Tr(x/a) for a≠0. Against 0 this gives Tr(1)=1. Between distinct nonzero a,b the equation reduces to Tr(t+t^(-1))=1 with t=a/b≠1. The six such t split into the two Frobenius triples, and inversion interchanges the triples (−1 is not a power of 2 mod 7). Their combined sum is 1, proving the trace assertion.

For e≥4 the lifted vectors (a,ℓ_a+ℓ_0) for nonzero a have pairwise polar symplectic products 1 and diagonal 0. Indeed against zero their quadratic values are 1, and each pair still has difference quadratic value 1. The polar Gram matrix J+I of size 2^e−1 has rank 2^e−2, exceeding ambient dimension 2e. This is the existing Gram obstruction; the torsor count shows exactly what happens below it.

## The rank-three quotient is governed by a quadratic form

Take e=3. With x≠0 the projected occupied values are precisely those with Tr(y/x³)=0: substituting a=t x gives y=x³(t+t²), whose range is the trace-zero hyperplane. In F₈, x^(−3)=x⁴. Thus the complement outside the vertical space Y is exactly the nonsingular locus of the quadratic form Q(x,y)=Tr(x⁴y).

Let U be a three-space disjoint from all small projected graphs. Denote its projection to X by P of dimension d and its vertical kernel by K of dimension 3−d. For each nonzero x in P all y in its fiber must have Q(x,y)=1. This forces K to annihilate P under the nondegenerate pairing Tr(x⁴y), hence K=P^⊥ by dimension. Consequently U corresponds to a linear map P→Y/P^⊥, equally to a bilinear form β on P, whose diagonal is 1 on every nonzero vector.

* d=0 gives the single vertical complement.
* d=1 gives exactly one map for each of seven lines P.
* d=2 gives exactly two maps for each of seven planes P: in a basis the diagonal bits are both one, while the off-diagonal bits sum to one.
* d=3 is impossible: a degree-at-most-two Boolean polynomial sums to zero on a 3-cube, whereas a function equal to one just off zero has odd weight seven.

## Disjointness is a fiber argument, not a matrix census

Vertical meets every other complement. Two type-d=1 complements have vertical kernels of dimension two and must meet. Two type-d=2 complements over the same P share their vertical kernels. For distinct type-d=2 projections P,P', choose nonzero x in their intersection. Above that x both fibers are affine lines in the same four-element affine plane `Tr(x⁴y)=1`. Their directions P^⊥ and (P')^⊥ differ, so they intersect. Thus only mixed d=1,d=2 pairs can be disjoint.

Such a pair is disjoint exactly when the projected line is not contained in the projected plane. If it is contained, the vertical kernels share a nonzero vector. If not, the only possible intersection is vertical and the annihilator relation makes it zero. Each of the seven lines avoids four planes, and each plane has two possible d=2 lifts: exactly 7·4·2=56 pairs. Consequently the largest compatible family has size two, less than the required five. Compare [the general rank-seven finite exclusion](https://github.com/eliottcassidy2000/math/commit/5732d4160611cb4e1e5dda2bcee2cc9dc837b743).

## A dimension-free restriction

For any e≥2 and gcd(s,e)=1 the same occupation rule for B(a,x)=a x^(2^s)+a^(2^s)x is Tr(y/x^(2^s+1))=0, with 1≤s<e. A second complement disjoint from the vertical would be a graph y=D(x) and require Tr(D(x)/x^(2^s+1))=1 for every x≠0. Expand D as a linearized polynomial sum c_i x^(2^i). Each exponent 2^i−2^s−1 is nonzero and not a multiple of 2^e−1. Summing over all x≠0 thus makes the trace sum zero, contrary to the odd right-hand side. This last argument requires no lift equations at all.

[Exact replay](replay.js) checks the local linear systems and the rank-three quotient census separately.

## Sharper row distance for the additive-address lift code

The torsor also identifies the row-distance code explicitly. A difference of lifts has the form h_a=t+B(a,·) for one t∈X* and an alternating bilinear form B of rank R. It has either no zero rows, if t is outside the image of a↦B(a,·), or exactly 2^(e−R) zero rows, by rank–nullity. Every nonzero alternating form has rank at least two, and rank two exists whenever e≥2. Thus the minimum nonzero row distance is 3·2^(e−2) for every e≥2 for the homogeneous code, or for the lift torsor whenever it exists. This gives uniqueness with fewer than half that many row errors, or one less than that many erasures, rather than asserting a new efficient decoder.

The weight enumerators in valid ranks e=1,2,3 are 1+z², 1+4z³+3z⁴, and 1+28z⁶+35z⁸, respectively. In e=3 there are seven nonzero alternating forms, all rank two, each giving four weight-six words and four weight-eight words as t varies. The zero form gives one zero word and seven weight-eight words. In general a fixed rank-R form contributes 2^R words of weight 2^e−2^(e−R) and 2^e−2^R words of full weight. This supplements the [general seam decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/597f63bf4531fadc0b4586c5b378bdaf1b7e8fd0/matrix-tournament/binary-seam-syndrome-decoder.md) in this special address model.
