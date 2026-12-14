# Exactly how many dyadic top bits two linked trace anchors can hide

This refines [Shannon's positive trace anchors](https://github.com/eliottcassidy2000/math/commit/7aca0ef56b2cf280496379e88fef8a7e06bc0d7d) and [Euler's finite commutator rule](https://github.com/eliottcassidy2000/abstract-structures/commit/d5c88e8d8ed3c04eb34b4099f6a8f69583d27a92). For a rank-g multi-period Tate matrix at level 2^j, j≥2, two linked trace anchors with irreducible reduction leave exactly 2^(g−d) possibilities for the top-digit vector, where d is an explicitly computable divisor of g. The diagonal entries never lose a bit. One primitive full-level toric vector label removes every remaining ambiguity; retaining the vector only one level down cannot, in general, do so.

## The complete fiber in the actual Kummer module

Let S,T be the two symmetric anchor matrices, with S invertible mod 2 and D=S⁻¹T irreducible mod 2. Put R=Z/2^j and O=R[D], an unramified ring of rank g, with O/2O=F=F_(2^g). The linked model identifies one common change H for both anchors, and their stabilizer is exactly H∈O× with H²=1: H commutes with D, and every element of O is self-adjoint for S. At j≥2 such H are precisely
```
H = ε I + 2^(j−1)M_e,      ε∈{1,−1}, e∈F,
```
where M_e is multiplication by e and any lift can be used. Indeed H≡1 mod 2, one of H−1,H+1 has valuation at most one, and their product is zero mod 2^j. Conversely all displayed elements square to one. The two choices of sign give the same action on the period vector.

Write C=K×/(K×)^(2^j) additively and set V=2^(j−1)C, an F₂-vector space, possibly discarding bounded torsion. If Q is the symmetric period matrix with entries in C, let Q# be its image under multiplication by 2^(j−1), now with entries in V. The exact congruence orbit is
```
Q' = Q + M_e^t Q# + Q# M_e                 (e∈F).
```
The quadratic term has coefficient divisible by 2^j. Every such change is realized by an allowed H; no implied independent rescaling of separate Kummer coordinates is used. In particular, diagonal entries of the correction vanish in V because it is an alternating sum of a matrix and its transpose in characteristic two. This formulation does not mistake a bounded torsion coordinate of C for a free 2^j-digit register. Where actual positive-definite valuation representatives are needed, the same period classes can be represented after adding large diagonal multiples of 2^j.

## A subfield measures the missing information

For every coordinate Q#_i in any basis of V, form the endomorphism X_i = Sbar⁻¹Q#_i of the F₂-vector space F (using the power basis from the anchor). Since M_e is Sbar-self-adjoint, normalization turns the last display into the commutator
```
e ↦ ([M_e,X_i])_i .
```
This map is F₂-linear. Its kernel is a subfield E of F: the elements commuting by multiplication with all X_i are closed under addition, multiplication and inverses of nonzero elements. Write E=F_(2^d). Rank-nullity gives exactly 2^(g−d) possibilities. No ambiguity remains iff all X_i are themselves multiplications by field elements.

There is also a direct support formula. Write each F₂-linear map uniquely as X_i(x)=Σ_(r=0)^(g−1) c_(i,r) x^(2^r). Multiplication by e commutes with it exactly if e^(2^r)=e for every r occurring with nonzero c_(i,r). Hence d is gcd(g, all those r). As examples, in prime rank the only possibilities are no loss or exactly 2^(g−1) alternatives. In the golden rank-two trace pair over Q₃, take valuation matrix diag(1,2). Reduction yields Dbar=[[0,1],[1,1]] and Q#=[[1,0],[0,0]] in the top valuation coordinate. Taking e=Dbar flips exactly the off-diagonal top digit, so there are two classes; the two diagonals stay put.

## One named primitive vector is enough

Name any primitive toric vector v at the full level 2^j, j≥3. If H fixes v, the negative sign is impossible: 2v has valuation one, whereas the correction on v is divisible by 2^(j−1). Thus M_e vbar=0. Since F is a field and vbar≠0, e=0. At j=2 absorb the sign into e and conclude the same way. A mark at the immediately lower level cannot generally help: every H=I+2^(j−1)M_e already fixes that whole lower module. This distinguishes the size of the geometric coefficient prime from the number of independent top-bit errors. It requires the linked experiment, and does not recover a matrix from the original unlinked tower.

## Fixed target bits cost quadratically; fixed transport bits cost linearly

A full primitive vector label supplies more than the necessary information. Normalize the global sign of a comparison and read chosen binary projections of its top change on one primitive vector v. The top change is e·vbar. At j≥3 choose the sign from the comparison mod 2^(j−1); at j=2 changing sign adds vbar. The projections below annihilate vbar and thus do not depend on that choice. Since e↦e·vbar is a binary isomorphism, choosing projections with common kernel E·vbar recovers the target using exactly g−d bits. For a bank chosen once for all targets, use common kernel F₂·vbar: g−1 bits then suffice uniformly. This is sharp by a rank-one target, since a field multiplication commuting with a rank-one operator preserves its binary image line and is therefore scalar. This mark reads actual vector transport and is different from [Euler's third rank-one shift](https://github.com/eliottcassidy2000/abstract-structures/commit/d78ca8d2ddb0058a8b989a878f996a27890368dc).

[Riemann's coordinate-bit repair](https://github.com/eliottcassidy2000/math/commit/298274c12de1a7eaad861de79288d44c5e2bd400) uses g−d off-diagonal target bits **chosen for the ambiguity space of the current target**. A fixed linear bank of target bits chosen before knowing the target is different, even on one free valuation component: it needs all g(g−1)/2 binary dimensions of alternating forms. To see this, fix one e that generates F over F₂. On the g(g+1)/2-dimensional space of symmetric matrices Q#, the map Q#↦M_e^t Q#+Q#M_e lands in alternating forms. Its kernel, after Sbar-normalization, is the space of self-adjoint endomorphisms commuting with M_e. The full commutant of this cyclic irreducible operator is the field of multiplications, all self-adjoint for the trace pairing, so the kernel has dimension g. Hence the image is the entire space of alternating forms. Any noninjective fixed linear target-bit bank therefore misses a realizable error for some Q#; representatives in the valuation component can be made positive definite by adding sufficiently large diagonal multiples of 2^j. Conversely reading all off-diagonal top bits determines every correction, since the diagonals are exact. Thus a universal transport mark needs g−1 bits, whereas universal fixed **linear target marks** need g(g−1)/2 bits even in the one-component problem. Neither bound is a claim about all conceivable nonlinear target measurements.

The fixed-target lower bound also holds for a fixed **nonlinear function of the top bits alone**, provided it may not use the lower digits to choose or modify its function. Indeed, for any nonzero difference Δ of alternating top-bit patterns, surjectivity supplies a lower reduction Q# for which Δ is an allowable ambiguity. Since j≥2, adding arbitrary top bits changes none of Q#. All alternating top-bit patterns are possible lifts at that same lower reduction. Thus any two patterns with difference Δ collide at some common lower read, so a universal function of the top patterns alone must be injective. A nonlinear read allowed to use the lower digits can instead choose a target-dependent basis and is not covered by this lower bound.
