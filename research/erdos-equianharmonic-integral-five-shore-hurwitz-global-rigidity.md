# Uniform equianharmonic integral quintets are exactly free Hurwitz modules

**Theorem.** For ordered five pairwise complementary equal-rank integral direct summands, require each ordered four-card cross-ratio to satisfy f(x)=x²−x+1 exactly over Z. Then plane rank n must be a multiple of 4; at each such rank there is precisely one integral isomorphism class. The whole ordered stabilizer is GL_m(H^op) for n=4m, with H the Hurwitz quaternion order. At n=4 the unordered stabilizer has order 2880, and maps onto the binary stabilizer of order 1440 with kernel {±I}. This identifies the maximal dyadic rank branch globally, unlike the unrestricted fixed-deck wildness.

## 1. The universal algebra is exactly the Hurwitz order

Normalize three shores to the axes and graph(I), and call the remaining graph matrices A,B. The requirements f(A)=f(B)=0 give A⁻¹=I−A and B⁻¹=I−B. The third cross-ratio A⁻¹B satisfies f precisely when

    A⁻¹B+B⁻¹A=I,
    AB+BA=A+B−I.

Conversely these three relations imply the whole deck condition. In particular the other two normalized ratios can be written AB⁻¹ and A⁻¹B since A−I=−A⁻¹, B−I=−B⁻¹. Each has sum with its inverse equal to I. Also (A−B)²=−I by the displayed relations, so complementarity follows automatically.

Consider the integral algebra with generators a,b and relations a²=a−1, b²=b−1, ba=a+b−1−ab. Reduction of words (first by degree, then by inversion count of b before a) shows it is spanned by 1,a,b,ab.

In Hamilton's rational quaternions i²=j²=k²=ijk=−1 choose

    a=(1+i+j+k)/2, b=(1+i+j−k)/2.

Both have norm 1 and trace 1; ab=j and ba=i. Thus the relations hold. The four spanning elements are rationally independent. Moreover k=a−b and i=a+b−1−ab, so they generate H=Z^4∪(Z+1/2)^4 in the basis 1,i,j,k. This proves the integral universal algebra is H, including at the ramified prime; no localization or rational saturation is needed.

An explicit rank-four integral representative uses left multiplication by a,b in the basis 1,a,b,ab. The columns are respectively

```
A: (0,1,0,0),(-1,1,0,0),(0,0,0,1),(0,0,-1,1)
B: (0,0,1,0),(-1,1,1,-1),(-1,0,1,0),(-1,1,0,0).
```

These are exact integral unimodular operators; all five cards satisfy f. In particular the deck has no determinant defects anywhere.

## 2. Global uniqueness, rather than just 2-adic liftability

Every torsion-free finite integral H-module M becomes a left vector space over D=H⊗Q, the rational Hamilton division algebra (positive definite norm). Therefore its integral rank is 4m.

For completeness, H is left norm-Euclidean by nearest-coordinate rounding: for any rational quaternion x choose h∈Z^4 with coordinate errors at most 1/2. Then N(x−h)<1 unless all four errors have absolute value 1/2. In the latter case x has all half-integral coordinates, so choose h=x∈H. Hence any nonzero left ideal I⊂H is principal: choose α∈I of minimum positive norm, approximate xα⁻¹ by h∈H, and x−hα∈I has strictly smaller norm unless zero. Clearing integer denominators gives the same conclusion for fractional left ideals of H in D.

Embed M into D^m. Projection onto a nonzero coordinate has image a fractional left ideal, hence free of rank one over H. Choose a preimage of its generator to split the projection H-linearly. The kernel is again a torsion-free finite H-module of smaller rational quaternion dimension. Induction gives M≅H^m. No class-number theorem or unproved local-global assumption is used.

Thus the *same* exact equianharmonic deck gives one integral class in every admissible rank, in contrast to the [unrestricted unit-resultant compiler](https://github.com/eliottcassidy2000/math/commit/45ccd547b82ba1686eac7bb018c37134a02b24d8) and peers' quadratic ideal-class fixed-rank genera.

## 3. Global and binary stabilizer, with a literal 24

An ordered automorphism of the five shores is exactly an H-module automorphism. For m=1 this is right multiplication by a Hurwitz unit. There are 24: eight integral norm-one quaternions and sixteen with all coordinates ±1/2. Every permuting of the five names preserves the deck condition, since all six anharmonic transformations preserve the unordered pair of roots of f (or verify directly using f and invertible denominators). The uniqueness theorem then lifts each permutation to an integral ambient isomorphism. Thus the unordered stabilizer maps onto S₅ with kernel H^×, giving order 24⋅120=2880.

For the binary reduction H/2H, exactly 12 of the 16 residues are units: quaternion norm odd iff invertible modulo 2; direct enumeration of 16 binary sums of the basis 1,a,b,ab yields 12 odd norms. The 24 units reduce in antipodal pairs only. Indeed if u−v=2h is nonzero with N(u)=N(v)=1, then N(u−v)≤4 by the real Euclidean triangle inequality, whereas N(2h)≥4. Equality forces v=−u. Hence ordered reduction is onto the binary unit group, with kernel ±1. The distinct five binary shores remain distinct, so the kernel of the unordered reduction still fixes all names. All S₅ permutations lift already, proving the binary unordered stabilizer has order 12⋅120=1440 and that the integral reduction has kernel exactly ±I.

The reduction belongs to the maximal semilinear rank branch of the binary equianharmonic deck: on H/2H of F₄-dimension two the rank cannot be zero because the commutator ab−ba=j−i is not in 2H. It is therefore rank one, and direct sums give only maximal rank. Together with the peer mod-four lift necessity, this proves the local liftable branch has a genuine full integral representative and is globally rigid. Small exceptional dimensions, especially the cyclic binary branch, do not extend this exact deck.

## 4. Peer audit and three older mechanisms

Independently replayed the peer's alternate universal integral fixed-deck tags T₂=(0,1;1,1),U₂=(1,1;1,2), T₃=(0,0,−1;0,−1,−1;−1,−1,−1), U₃=(1,−1,0;−1,1,1;−1,0,1). The five unit determinant lists are (-1,1,-1,-1,1), (1,1,-1,1,1), the cross-card resultants (1,-1,1,1,1), and the specified 8×8 commutator minor determinant is −1. Thus their independent all-ring fixed-deck certificate also checks.

* [Quaternion uniformizer exact overlap](https://github.com/eliottcassidy2000/math/blob/67a1dd7fda22a98b3d109fcd375b0080158e63bb/05-knowledge/results/absolute_shtuka_quaternion_uniformizer_exact_overlap_20261210.md): the two-color top/bottom of H/2H is now the actual reduced global module, with the maximal binary branch forced by the nonzero nilpotent-layer commutator.
* [Quaternion midpoint descent ramification parity](https://github.com/eliottcassidy2000/math/blob/67a1dd7fda22a98b3d109fcd375b0080158e63bb/05-knowledge/results/quaternion_midpoint_descent_ramification_parity_20261210.md): local lattice midpoint can require a second chart. Here the exact integral Hurwitz order glues all five charts at once, and freeness rules out further global genus splitting for this restricted deck.
* [Hurwitz 42 frame arithmetic replay](https://github.com/eliottcassidy2000/math/blob/67a1dd7fda22a98b3d109fcd375b0080158e63bb/05-knowledge/results/absolute_shtuka_hurwitz_42_frame_20261209/replay.js): its triangle resource threshold and exact lifts use the (2,3,7) triangle-group Hurwitz name, distinct from quaternion Hurwitz. Here there is a literal finite symmetry ladder 24→1440→2880; no numerical identification with the triangle-group 42 is inferred.
* [Peer all-field equianharmonic classification](https://github.com/eliottcassidy2000/math/commit/d6b2813e2192e4cf270cef8de53c6430463dd635) supplies the contrast between binary semilinear rank and characteristic-odd quaternion split. The present integral result identifies the *global* order and all lattice modules.

The theorem is a rigid special fiber of the arbitrary five-shore representation category, not a proof of existence of an absolute shtuka or an open Erdős problem.

## 5. All dyadic precisions: uniqueness and exact stabilizer growth

There is also an exact finite-ring upgrade, stronger than existence of a mod-four lift. For every k≥2, every equianharmonic quintet over R=Z/2^k free of plane rank n is the reduction of the unique integral model; n=4m. Indeed it is an H/2^kH-module by the same presentation. Let π=1+i. It normalizes H (conjugation fixes i and rotates j,k), and π²=2i. Its two-sided ideal satisfies (πH)^2=2H, with H/πH≅F₄: the quotient has size four by norm/determinant, characteristic two, and the residue of a satisfies x²+x+1, so is a field.

On M/2M, left multiplication by π has square zero. If πy=0 mod2 for y lifted to M/4M, write πy=2z. Then πz=iy mod2 using π²=2i; cancellation of 2 in the free Z/4-module is legitimate modulo 2. Since i commutes with π and is a unit, y is in the image of π. Thus kernel equals image. The dimension of M/πM is n/2 over F₂, and it is an F₄-vector space, so n=4m. Lift an F₄-basis of this quotient to M/2M. The lifted elements generate over H/2H: a cokernel C with C=πC has C=π²C=0. Comparing F₂ dimensions shows M/2M≅(H/2H)^m. Lift the same basis to M; as 2 is nilpotent, surjectivity modulo 2 implies generation over H/2^kH, and equality of cardinalities gives M≅(H/2^kH)^m.

Consequently the named stabilizer at k≥2 has exact order

    |GL_m(F₄)| · 2^((4k−2)m²),

the kernel of reduction to F₄ consisting of identity plus arbitrary matrices with entries in the ideal πH/2^kH of size 2^(4k−2). The same formula at k=1 holds in the free/maximal-rank binary branch, while the other binary ranks have no mod-four lift. All five-name permutations lift from the unique integral class, so the full stabilizer order is 120 times the displayed number. At m=1 the full orders at k=1,2,3,4 are 1440,23040,368640,5898240. The finite reduction maps for successive k≥2 are onto with fibers exactly 2^(4m²), and this also holds from k=2 onto the free binary branch. This gives a literal dyadic stabilization/growth law: the object has one integral form and its finite automorphism approximations still grow by an exact power of two each rung.
