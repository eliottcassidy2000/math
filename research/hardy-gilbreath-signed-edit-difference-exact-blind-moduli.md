# The signed 61–71 edit difference is blind exactly mod 2, 3, and 4

Let X_p be the total edits at prime p in a uniformly chosen minimum tree of the 61 CRT fences. Compare the two prime sets of the weight-3 join. For an integer m≥2, the law of (X_61−X_71) mod m is identical under those choices **if and only if m is 2, 3, or 4**. In those three cases the residue itself is uniform. This extends [Littlewood's exact mod-4 invisibility](https://github.com/eliottcassidy2000/math/blob/4124497291e5de559f1cc0235029b2a9eb9ba60d/research/littlewood-gilbreath-fence-mixed-precision-hidden-join.md). Distinct laws need not improve the decision under the unequal prior.

## Roots of the count polynomial

The high join options shift the signed difference by 2. The other high joins do not add any random signed difference: the only other variable high inventory is at weight 10, and both its options have 71 but not 61. Up to a fixed monomial the noise polynomial is the product of the five independent weight-2 chart polynomials. For primitive m-th root ζ and m≥3, the two Fourier coefficients can agree only if that product vanishes at ζ; the shift multiplier ζ² is different from 1.

In the full 24-chart give labels 61 and 71 weights z and z⁻¹ and the other two weights 1, and put t=z+z⁻¹. Up to its nonzero normalization, the tree Laurent polynomial is
```
(t+1)(t+2)^12(3t+2)^3 t^2(t+4)^2 .
```
Here is the substitution into [the S4 determinant](https://github.com/eliottcassidy2000/math/blob/6d76ff016fa19be3bc525ad2e4a050d89f772599/research/hardy-gilbreath-full-fence-prime-count-binomial-law.md). The weight sum is 2(t+1); the standard block has determinant 4(t+2)² and second elementary eigenvalue sum 3(t+2)². For the determinant, the contrast of the unmarked slots has eigenvalue t+2, and the three-dimensional block constant on those two slots has minors summing to 4(t+2). For the second elementary sum, the four-label squared trace is 10t²+8t−8. The sign twist therefore has determinant 4(3t+2)(t+2)². Opposite pairs have weights 2,t,t, giving quotient determinant 3t(t+4). Combining these blocks gives the displayed factors. At a unit root, t is a real algebraic integer in [−2,2]; the rational root −2/3 cannot occur. Thus the full chart vanishes at exactly the primitive roots of orders 2, 3, and 4.

The smaller charts give no additional unit-root orders. The 18-chart never edits 61; its only variable label here is 71. Whitening the two positive-semidefinite edge Laplacians by their sum gives a polynomial proportional to ∏(1−a+a/z) with 0≤a≤1, whose only possible unit-root zero is −1. The 3-chart contributes a monomial; the 4-chart contributes 2+z+z⁻¹; and the 10-chart contributes, by enumerating its 64 trees,
```
4 z^−4 (z+1)^2 (z²+z+2).
```
The quadratic roots have modulus √2. The table of unnormalized 10-chart counts at exponents −4,−3,−2,−1,0 is (8,20,20,12,4). It follows by assigning each edge weight z^[1{61 edited}−1{71 edited}] in the [pinned census](https://github.com/eliottcassidy2000/math/blob/3d1cf9dc5681911e5f2c82d95ca2fe9c62d70e21/research/gilbreath-span-200-optimal-fence-census-and-permutation-components.md), then testing all edge subsets of size nine in the ten-vertex chart.

So there are no primitive-root zeros for m≥5, proving visibility at every such modulus. At m=2,3,4 all nonconstant characters vanish already in the full chart, proving uniformity. The difference stays uniform after the other independent additions.

## Exact full-chart replay

Multiplying the 24-chart Laurent polynomial by z^23 gives degree at most 46. The following integer cofactor replay checks the factorization at 47 distinct z values:
```js

const permutations=a=>a.length?a.flatMap((v,i)=>permutations(a.filter((_,j)=>i!==j)).map(b=>[v,...b])):[[]];
const A=permutations([0,1,2,3]), E=[];
for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++){
 const d=A[i].map((x,k)=>x!==A[j][k]?k:-1).filter(k=>k>=0);
 if(d.length===2)E.push([i,j,Number(d.includes(2))-Number(d.includes(3))]);
}
function det(A){A=A.map(r=>r.slice());let prev=1n,sign=1n,n=A.length;for(let k=0;k<n-1;k++){
 if(A[k][k]===0n){let h=k+1;while(h<n&&A[h][k]===0n)h++;if(h===n)return 0n;[A[k],A[h]]=[A[h],A[k]];sign=-sign;}
 const p=A[k][k];for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++)A[i][j]=(A[i][j]*p-A[i][k]*A[k][j])/prev;for(let i=k+1;i<n;i++)A[i][k]=0n;prev=p;
}return sign*A[n-1][n-1];}

function shiftedCof(z){
 const L=Array.from({length:24},()=>Array(24).fill(0n));for(let [i,j,d] of E){const w=z**BigInt(d+1);L[i][i]+=w;L[j][j]+=w;L[i][j]-=w;L[j][i]-=w;}
 return det(L.slice(1).map(r=>r.slice(1)));
}
function shiftedFormula(z){
 const t=z*z+1n;
 return (t+z)*(t+2n*z)**12n*(3n*t+2n*z)**3n*t**2n*(t+4n*z)**2n*z**3n;
}
for(let z=1n;z<=47n;z++)if(shiftedCof(z)*shiftedFormula(1n)!==shiftedCof(1n)*shiftedFormula(z))throw Error(String(z));

```
This is a finite repair-ledger test, not a result about prime occurrence.
