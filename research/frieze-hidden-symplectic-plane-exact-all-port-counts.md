# Exact completion counts for a hidden symplectic plane, at any number of ports

The [higher-pivot obstruction](https://github.com/eliottcassidy2000/math/blob/c5e5fea75f2157abff6e546136b650e7ff783cdb/research/frieze-higher-pivot-independent-completions-and-hidden-pairing.md) finds 88 orthogonal pairs in a hidden plane modulo 4, instead of the 256 a product rule suggests. The following counts all labelled port tuples with a prescribed mutual Gram, at every prime-power precision, when the hidden block is a plane.

## Zero mutual labels

In a perfect alternating plane over R=Z/p^e, write F_e(k) for the number of ordered k-tuples whose mutual brackets all vanish. For e>=1 and k>=1,
```
F_e(k) = p^(ek) + [p^(ek)-p^((e-1)k)] (p+p^2+...+p^e).
```
If the tuple has a primitive vector, all its entries must lie on the unique free line spanned by that vector: the orthogonal of a primitive vector is exactly its own line. There are (p+1)p^(e-1) free lines, each giving p^(ek)-p^((e-1)k) tuples with a primitive entry. Primitive tuples are thus counted once. If all vectors are divisible by p and e>=2, divide the vectors by p and impose the condition modulo p^(e-2); each such vector has p^2 lifts modulo p^(e-1). This gives the remaining p^(2k)F_(e-2)(k). The base cases are F_0(k)=1 and F_1(k)=1+(p+1)(p^k-1). Solving this two-step recurrence gives the formula.

In the mod-4 example the plane has 16 choices at a single port, 88 at two, 400 at three, and 1,696 at four. The other frame in that example has an isotropic kernel of size 4 and therefore has 4,16,64,256 choices at those arities. The visible anchor Gram and all zero port labels agree. When the anchor kernel has radical Z and quotient a perfect plane over Z/p^d (scaled by p^(e-d) in the ambient ring), multiply F_d(k) by |Z|^k; the mutual form factors through the quotient. CRT multiplies the independent local counts.

## Nonzero prescribed Gram

Let Delta have k labeled ports and let a<e be the minimum valuation of a nonzero prescribed edge. Divide all labels by p^a and test the rank-two Plücker relations at a unit pivot modulo p^(e-a), as in the [marked-return criterion](https://github.com/eliottcassidy2000/math/blob/3c70aaaf945ca8bbe0dc292179ad504d661b2e19/research/frieze-tournament-simplex-marked-return-multiplicity.md). Failure gives zero. Otherwise the count in the plane, *before* quotienting by frame change, is
```
|SL2(Z/p^e)| p^(a(k-3)) (1+p+...+p^a).
```
Indeed a pivot row lattice of index p^a and type b<=c, b+c=a, contributes p^b gauge orbits by the [orientation count](https://github.com/eliottcassidy2000/math/blob/1f3678f22f9af778b9e4de6c14426f4ab9bddac8/research/frieze-nonunit-pivot-sl2-gauge-orbits.md). The pivot's GL2 stabilizer has p^(2a) elements and its determinant image has p^c elements, hence its SL2 stabilizer has p^(a+b) elements. Therefore each row lattice contributes |SL2|/p^a actual pivot frames, independently of type. There are 1+p+...+p^a such lattices, and for each frame the remaining completion factor is p^(a(k-2)). This gives the displayed formula. For k=2 the negative exponent is just the division by the pivot stabilizer factor, with an integral result.

Thus every Gram in one hidden plane has an exact count (or an exact rejection). This measures modular completion; it does not provide a loaded equal-area rectangle.

Direct tuple enumeration checked the zero case at (p,e,k)=(2,1,5),(2,2,3),(2,3,2),(2,4,2),(3,1,4),(3,2,2),(5,1,3), in addition to the original mod-4 two-port example.
