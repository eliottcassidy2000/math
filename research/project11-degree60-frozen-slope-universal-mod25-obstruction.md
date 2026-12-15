# The degree-60 quartet must break its original slope symmetry at the first extra digit

The [growing tower](https://github.com/eliottcassidy2000/math/blob/30459a23eace691ed61cea8c313d98fb0523d193/research/project11-named-quartet-coherent-unramified-tower.md) preserves the four original phase addresses 0,18,21,27 while allowing the two coordinates to move. But in *every* containing unramified extension, no lift modulo 25 can keep the slope, after dividing out its Teichmüller eigenline, fixed by σ³. This holds for arbitrary coordinate corrections, not merely corrections in the private axes. It separates a finite-field clock repair from preserving Frobenius transport on the comparison slope.

Let S=σ³ and i=[2] in Z_5, so i²=−1. Write the lifted point at phase 0 as (U,V); same-slice points at the other phases are (S^n U,S^n V) for n=6,7,9. In the residue model the X eigenline satisfies SX=−i X; the slope is a unit times X^(−1). Freezing normalized slope means exactly Sλ=iλ modulo 25, where λ is the common slope. The cubic summand is fixed by S. Consequently in the original chosen residue chart (S−1) v=3, with v the residue of V. In another chart in the mixed-line orbit transport the result by Frobenius.

Put W=λ U. For a common line, subtract its phase-zero equation from each of the other three. The hypothesis on λ gives

    (S^n−1)V = (i^(−n) S^n−1) W   (n=6,7,9).

The unknown intercept has dropped out; no restriction on U or V beyond the old residue is necessary. Eliminate W using n=6 against n=7 and n=9. After division by the invertible S^6, the resulting two polynomials annihilating V are

    f(T) = (1+i)T^7 + (1−i)T − 2,
    g(T) = (1−i)T^9 + (1+i)T³ − 2.

Both contain D(T)=(T−1)(T−i). Their monic common factor is exactly D over Q_5, and the resultant of the quotient polynomials is 5 times a unit. For an integer certificate use i≡7 mod 25. In increasing coefficient order f/D and g/D are

    a = (14,8,0,6,14,8)
    b = (14,16,2,19,0,8,2,19).

The row-shift Sylvester matrix with seven shifts of a followed by five shifts of b has determinant 10 mod 25. The adjugate therefore gives polynomials over Z/25 with a linear combination of a,b equal to 10; multiplying by D shows 5D(S)V=0 mod 25. But D(S)v=(1−2)·3≠0 mod 5. This contradiction works without knowing the ambient degree or its trace. In conjunction with the tower upper bound it shows that a successful mod-25 repair *must* move the comparison slope out of the original invariant eigenline, even when the residue marks and original shifts themselves stay fixed.

## Determinant replay

```js
const a=[14,8,0,6,14,8], b=[14,16,2,19,0,8,2,19], n=12;
const m=x=>(x%25+25)%25;
const H=Array.from({length:n},(_,j)=>Array.from({length:n},(_,k)=>
  j<7?(a[k-j]??0):(b[k-(j-7)]??0)));
let det=1;
for(let j=0;j<n-1;j++){
  const r=H.findIndex((row,k)=>k>=j&&row[j]%5!==0);
  if(r<0)throw Error("nonunit pivot");
  if(r!==j){[H[j],H[r]]=[H[r],H[j]];det=m(-det);}
  const d=H[j][j]; let iv=1;while(m(iv*d)!==1)iv++;
  det=m(det*d);
  for(let k=j+1;k<n;k++){
    const c=m(iv*H[k][j]);
    for(let s=j;s<n;s++)H[k][s]=m(H[k][s]-c*H[j][s]);
  }
}
if(m(det*H[n-1][n-1])!==10)throw Error("resultant");
```

## Archive connections and source boundary

[Marked torus eigenline transport](https://github.com/eliottcassidy2000/math/commit/d1860a4e2e6fa4f010f6ef7b9b3b2452f75aec15) motivates treating frozen covariance as a separate hypothesis, not an automatic part of transport. [Affine determinant shell resultants](https://github.com/eliottcassidy2000/math/commit/b46105545a45e088e333166dabdfc2ff1f538de5) suggest eliminating the comparison partner before bounding ambient degree. [Joukowski transfer](https://github.com/eliottcassidy2000/math/commit/1fe2fc60bd57c7912459dc2fda5c6226cdc963c0) motivates comparing different spectral presentations, but real interlacing does not imply this Witt-ring identity. See also [the atlas: ramified Frobenius](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/ramified-frobenius) and the [Witt-shear translation](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/witt-shear-vs-linearized-determinant-at-fixed-bidegree.md). This is an obstruction for the named degree-60 fixture and a specified slope symmetry, not an obstruction to choosing an unrestricted slope or a claim about the released Lean-selected pivot.
