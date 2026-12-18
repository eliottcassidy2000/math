# Exact two-variable corner budget at every first odd Witt step

This completes the [odd-prime counterexamples](https://github.com/eliottcassidy2000/math/blob/007b1261c8276c0e27fa042c8c974892b5e05d92/research/ramanujan-witt-odd-prime-corner-breaks-box-bound.md). In characteristic p odd, with L=p², the minimum dimension of a quotient of K[x,y]/(x^L,y^L) retaining x^(L−p)y^(L−p) is exactly
```
(L−1)(L−2p+3) = (L−p+1)² − (p−2)².
```
Thus p=3,5,7,11 give 48,432,1824,12240. The previous 437 at p=5 is improved to the sharp **432**. The same optimum holds for even powers L=p^(2s), over every field of characteristic p. The lower bound is valid for every L=p^s with s≥2, and is sharp after passing to an algebraic closure. No extension is needed at the first odd step.

## General lower bound by the first polynomial relation

By the perfect pairing in the earlier note, minimize rank of multiplication by a polynomial with [x^(p−1)y^(p−1)]g≠0. Set e=2p−2. The leading homogeneous part has degree ≤e; if it is below e, the monomial footprint bound already gives rank at least L(L−e+1), larger than asserted. Otherwise consider only the homogeneous part of degree e, which lower-bounds the original rank by the degree filtration. It cannot be a pure e-th power of a linear form: binom(2p−2,p−1) is zero mod p.

Up to degree t=L−e−1, multiplication by g is injective since the output has degree <L. At t=L−e+k in the first half of the graded rank profile, 0≤k≤e/2−1, a killed product has the form A x^L+B y^L with A,B homogeneous of degree k, and must be divisible by g. The pair is unique because k<L. Any two such pairs have zero determinant: elimination shows g divides the determinant times x^L and times y^L, hence divides the determinant, whose degree 2k is <e. Consequently all pairs are multiples, by homogeneous polynomials, of a single primitive pair. If that primitive pair has positive degree, the dimension of pairs is at most k. If it has degree zero, its combination of x^L and y^L is a pure L-th power of a linear form over the algebraic closure, and g cannot divide that pure power. At least one factor of positive degree must then divide the multiplier of each valid pair, which again leaves dimension at most k. This includes k=0.

The domain dimension in this range is t+1; the rank is at least L−e+1. Reflect the rank profile by the perfect full-box top pairing: the ranks at t and 2(L−1)−e−t coincide. Thus the lower profile is 1,…,L−e, then L−e+1 for e−1 layers, then its reflected ramp. The total is (L−1)(L−e+1).

## An optimal quotient over the ground field

Take the homogeneous polynomial defined on y=1 by
```
g(X,1) = (X^(p−1)+1) · X · (1+X+...+X^(p−2)).
```
It has degree e and central coefficient 1. The second factor's roots are 0 and the elements of F_p other than 0 and 1. The first factor has distinct roots in F_(p²), because 2(p−1) divides p²−1, and none lie in F_p. Hence g divides x^L y−x y^L when s is even (here s denotes the exponent of p in L). This is a relation with a primitive pair of degree one. Its multiples give exactly k independent relations on each of the middle layers in the lower-bound argument, so the lower profile is attained. Taking the quotient by Ann(g) gives the stated dimension. It retains the whole Frobenius subring since the corner is its socle.

For any s≥2 over an algebraic closure, use x^(L+1)+y^(L+1), a product of L+1 distinct linears. Choose e of the roots so their (p−1)-st elementary symmetric function is nonzero. In any set of at least e+1 distinct elements, if this symmetric function vanished on every e-subset, comparison of two added elements would force the previous symmetric function to vanish on every (e−1)-subset; iterating reaches the impossible vanishing of e_0. The resulting degree-e divisor has nonzero central coefficient and the same degree-one relation. This also isolates the field issue: the degree-one relation may use a split root configuration, but at the first step the coefficients already descend to F_p. The [shared line bank field calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/81f6d70a682ebf00f69b54529730af0d9dc1d14f/sources/witt-shared-line-bank-generic-extension-degree.md) has genuine generic extension costs; this special structured corner does not.

## Exact sample replay

```js

function layerRanks(p,c){
 const L=p*p,e=c.length-1,out=[];
 for(let t=0;t<=2*(L-1)-e;t++){
  const a=Array.from({length:L},(_,i)=>i).filter(i=>t-i>=0&&t-i<L);
  const b=Array.from({length:L},(_,i)=>i).filter(i=>t+e-i>=0&&t+e-i<L);
  const M=a.map(i=>b.map(j=>c[j-i]??0));
  let k=0;
  for(let j=0;j<b.length;j++){
   const z=M.findIndex((r,i)=>i>=k&&r[j]);
   if(z<0)continue;
   [M[z],M[k]]=[M[k],M[z]];
   for(let i=k+1;i<M.length;i++)if(M[i][j]){
    const u=M[k][j],v=M[i][j];
    for(let l=j;l<b.length;l++) M[i][l]=(u*M[i][l]-v*M[k][l]+p*p)%p;
   }
   k++;
  }
  out.push(k);
 }
 return out;
}
const sum=a=>a.reduce((x,y)=>x+y,0);

for(const p of [3,5,7,11]){
 const c=Array(2*p-1).fill(0);
 for(let j=1;j<=p-1;j++){ c[j]++; c[j+p-1]++; }
 const L=p*p;
 if(sum(layerRanks(p,c))!==(L-1)*(L-2*p+3)) throw Error("rank");
}
```

This compresses the Frobenius corner quotient, not a prescribed coefficient table, and does not identify a Lean lattice. The older [Golay cap and secant archive](https://github.com/eliottcassidy2000/math/blob/3a472a4ef8db787803c7fb6d58ff18199ad336e2/05-knowledge/results/fermat_golay_midpoint_caps_paley_secant_rule_20261212.md) similarly uses the named incidence rather than the ambient field size; here the actual invariant is the first syzygy degree, which controls the entire symmetric graded rank profile.
