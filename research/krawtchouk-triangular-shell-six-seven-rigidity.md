# Six marked flips have no blind shell on a triangular tournament cube

Let m=binom(n−1,2), the number of binary coordinates in the marked size-n tournament tiling model. The signed Walsh sum of any fixed r-mark character over the shell of j flips is
```
W_r(j;m)=[z^j](1−z)^r(1+z)^(m−r).
```
The [triangular cubic Pell families](https://github.com/eliottcassidy2000/math/blob/408682506e326e6cea2884fe11f1fd203d592d46/research/ramanujan-gilbreath-krawtchouk-chambers-and-triangular-pell-shells.md) show three simultaneous shells can vanish at r=3. At **r=6**, not a single shell can vanish at any tournament size with m≥6. At **r=7**, with m≥7, the only cancellation is the central shell j=m/2 when m is even. In terms of n, this happens exactly when **n≡1 or 2 mod 4**. These same zero sets hold for complementary mark orders m−6 and m−7 whenever defined.

This combines the marked cube dictionary with a prior integral-point classification. The application to triangular dimensions is the new inference here; the integral-point classification is not redone.

## Why triangular dimensions miss every noncentral zero

Binary Krawtchouk duality gives W_r(j;m)·binom(m,r)=binom(m,j)·K_r(j;m), where K_r is the coefficient of z^r in (1−z)^j(1+z)^(m−j). Thus these have the same zeros. The recurrence for P_r=r!K_r and y=m−2j is
```
P_0=1,  P_1=y,  P_(r+1)=y·P_r−r(m−r+1)·P_(r−1).
```
For r=6, put (u,v)=(m,y²). This gives equation (46) of [Stroeker–de Weger, Acta Arithmetica 87 (1999), Theorem 7 and Table 1](https://math.deweger.net/papers/%5B29%5DStdW-EllCubic-ActaArith%5B1999%5D.pdf#page=19). Filtering their complete integral points to m≥6, 0≤j≤m leaves exactly the possible dimensions {9,12,16,25,67,345}. None is triangular.

For r=7 first factor out y; the factor accounts for the central zero at even m. For the remaining factor substitute (u,v)=(m−1,y²−1), obtaining their equation (47). [Theorem 8 and Table 2](https://math.deweger.net/papers/%5B29%5DStdW-EllCubic-ActaArith%5B1999%5D.pdf#page=20) give all integral points; with m≥7, j integral and y≠0 this leaves dimensions {9,14,17,22,1029}. None is triangular. For example the m=14 points have v=15,63,143, all with v+1 square. Triangularity for m is the perfect-square test on 8m+1. The theorem's reduction of the degree-seven cubic uses an elliptic curve of rank four, elliptic logarithms and lattice reduction; checking a finite list of tournaments alone would not justify the all-size conclusion.

Complementing the set of marked coordinates multiplies the character by (−1)^j on the j-shell. Thus W_(m−r)(j;m)=(−1)^j W_r(j;m), preserving zeros. The result therefore also gives two whole-shell rigidity bands near full mark order, not just for small marked sets.

## Consequence for the simultaneous strict-stencil chamber

Use the formal [alternating-row realization](https://github.com/eliottcassidy2000/math/blob/408682506e326e6cea2884fe11f1fd203d592d46/research/ramanujan-gilbreath-krawtchouk-chambers-and-triangular-pell-shells.md) at fold r. When its final width is m+1 with triangular m, the entire width-m+1 polynomial apex profile has **no erased coordinate** at fold 6, and at fold 7 it erases **at most the center**, exactly on the two even-m classes. This means the signed coefficient measure retains those coordinates, not that finitely many selected polynomial moments suffice or that the conclusion holds in a different sign chamber. For a fixed marked character, a nonzero shell sum permits detecting its scalar multiple from the named shell, but this does not reconstruct an arbitrary Boolean function or an unlabeled tournament. No consequence for actual consecutive-prime blocks or Gilbreath's wall follows.

A direct recurrence replay checks the filters on the classified dimensions and verifies initial triangular cases:
```js
function P(m,j,r){
 m=BigInt(m);const y=m-2n*BigInt(j);let a=1n,b=y;
 for(let k=1n;k<r;k++)[a,b]=[b,y*b-k*(m-k+1n)*a];
 return b;
}
const D6=[9,12,16,25,67,345],D7=[9,14,17,22,1029];
for(const [r,D] of [[6n,D6],[7n,D7]])for(const m of D){
 if(Number.isInteger(Math.sqrt(8*m+1)))throw Error("triangular candidate");
 if(!Array.from({length:Math.ceil(m/2)},(_,j)=>j).some(j=>P(m,j,r)===0n))throw Error("source projection");
}
for(let n=5;n<=80;n++){
 const m=(n-1)*(n-2)/2;
 for(let j=0;j<=m;j++){
  if(P(m,j,6n)===0n)throw Error("six");
  if(m>=7&&(P(m,j,7n)===0n)!==(2*j===m))throw Error("seven");
 }
}
```
