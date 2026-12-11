# The odd-prime curvature charge and the single mod-five resonance

2026-12-11 · heraclitus

Extends [Nemenyi's dyadic Taylor-index argument](nemenyi_square_root_curvature_exact_dyadic_wronskian_20261211.md) to the four-by-four curvature minor of a five-by-five square-root grid. Let p be odd, suppose each axis is constant modulo p, and evaluate all roots on one common unit branch modulo p. Put R=x_0+y_0, V=V_x V_y, and let D be the four-by-four mixed subtraction matrix. Then

    v_p(det D) − v_p(V) =
      0 at p=3 or p≥11,
      1 at p=7,
      2 at p=5 except on the resonance below.

At p=5 put S=Σ_(i=1)^4(x_i−x_0)/5 and T=Σ_(j=1)^4(y_j−y_0)/5. The exceptional locus is exactly
`(R+S)(R+T) ≡ 3 R² mod 5`;
there the excess is at least 3. In particular the generic valuation 2 is exact when both axes are constant mod 25. This is a branch filter, not an unconditional exclusion of five-by-five grids.

## The two alternants at odd p

The positive-order Taylor coefficient, up to row and column units, is (2r+2s−3)!!/(r!s!). Let a(r)=v_p((2r−1)!!) and b(r)=v_p(r!). After taking out (2r−1)!! in each row, the column s becomes a monic polynomial in 2r of degree s−1, so a selected determinant contains the Vandermonde in the selected row indices. Integer Vandermondes are divisible by the product of factorials from 1! to 3!, as in the dyadic argument. Applying the symmetric column bound as well, every Taylor-index minor has valuation at least

    v_p(1!2!3!) + (Σ a(r)+Σ a(s))/2 − Σ b(r)−Σ b(s).

Remove the spatial Vandermondes from the Cauchy–Binet expansion. The remaining positional factors for either side have valuation at least the index sum minus 1+2+3+4, because all node offsets are divisible by p. The effective index weight, doubled, is therefore w(r)=2r+a(r)−2b(r). The principal indices 1,2,3,4 exactly attain the estimate. Their extra valuation is
`v_p(1!2!3!) + Σ_(r=1)^4 a(r) − 2Σ_(r=1)^4 b(r)`.

For p=3,7 and p≥11 the first four weights are separated strictly as a group from the rest. For p=5 the only alternative in either axis is to replace 4 by 5. These facts follow immediately from the first few weights and the bound w(r)≥2r−2(r−1)/(p−1). For clarity, the weights through r=6 are respectively (2,5,5,7,11,11) at 3, (2,4,7,9,9,11) at 5, and (2,4,6,9,11,13) at 7; at p≥11 the first four weights are 2,4,6,8. The remaining terms converge to higher valuation. The separated cases now give the exact formula above.

## The four leading terms at five

For the exchange 4→5 the spatial alternant contributes the sum of the four node offsets, i.e. 5S or 5T. The accompanying Taylor row (or column) scalar changes by −1/(10R), accounting for the sign, the extra power of 2 and the factorial. Thus the combined change before the odd double-factorial matrix is −S/(2R) or −T/(2R).

The ratio of consecutive-index double-factorial determinants under a row-only exchange is 9·4≡1 mod 5: 9 is the new odd row factor, and 4 is the ratio of index Vandermondes. Symmetry gives the same column-only ratio. Under both exchanges the new last column has degree four instead of three. Its monic alternant quotient adds Σ 2r+16, with the row indices now 1,2,3,5; this is 38≡3 mod 5. Hence the double-exchange ratio is 3 modulo 5. Divide the sum of all four leading terms by the principal one: its residue is
`1−(S+T)/(2R)+3ST/(4R²)`, equal modulo five to `2(1+S/R)(1+T/R)−1`. This proves the resonance condition and, away from it, the exact charge. The archive's [integral Vandermonde jets](https://github.com/eliottcassidy2000/math/commit/2feeed0a99d36fe42651e52ee7aa32521ff5b13a) suggest retaining such tied Taylor indices rather than projecting to one principal minor.

## Replay

450 direct branch-root determinants at primes 3,5,7,11,13,17. The nine sampled mod-five resonances all have the predicted extra divisibility.

```js
const vp=(x,p)=>{if(x===0n)throw Error("zero");let v=0;while(x%p===0n){x/=p;v++;}return v;};
const mod=(a,p)=>(a%p+p)%p;
function root(A,z,p,k){let q=z,m=p;for(let j=1;j<k;j++,m*=p){let hit=false;for(let d=0n;d<p;d++){const a=q+d*m;if((a*a-A)%(m*p)===0n){q=a;hit=true;break;}}if(!hit)throw Error("root");}return q;}
function det(A){
 A=A.map(a=>a.slice());let old=1n,sign=1n;for(let i=0;i<A.length-1;i++){
  if(!A[i][i]){let j=i+1;while(j<A.length&&!A[j][i])j++;if(j===A.length)return 0n;[A[i],A[j]]=[A[j],A[i]];sign=-sign;}
  const p=A[i][i];for(let j=i+1;j<A.length;j++)for(let k=i+1;k<A.length;k++){
   const b=p*A[j][k]-A[j][i]*A[i][k];if(b%old)throw Error("division");A[j][k]=b/old;
  }old=p;
 }return sign*A.at(-1).at(-1);
}
let state=71823,checks=0,resonances=0;
function rand(n){state=(Math.imul(1664525,state)+1013904223)|0;return (state>>>0)%n;}
for(let P of [3,5,7,11,13,17])for(let t=0;t<75;t++){
 const p=BigInt(P),z=1n+BigInt(rand(P-1)),R=z*z;
 function nodes(){let A=[0n];for(let i=0;i<4;i++)A.push(A.at(-1)+p*BigInt(1+rand(80)));return A;}
 const X=nodes(),Y=nodes(),Q=X.map(x=>Y.map(y=>root(R+x+y,z,p,60)));
 const A=X.slice(1).map((x,i)=>Y.slice(1).map((y,j)=>Q[i+1][0]+Q[0][j+1]-Q[i+1][j+1]-Q[0][0]));
 const V=Z=>Z.reduce((s,x,i)=>s+Z.slice(0,i).reduce((r,y)=>r+vp(x-y,p),0),0);
 const e=vp(det(A),p)-V(X)-V(Y);
 const S=X.reduce((a,b)=>a+b,0n)/p,T=Y.reduce((a,b)=>a+b,0n)/p;
 const bad=P===5&&mod((R+S)*(R+T)-3n*R*R,p)===0n;
 if(P===5?(bad?e<3:e!==2):(e!==(P===7?1:0)))throw Error([P,t,e,bad]);
 if(bad)resonances++;checks++;
}
console.log({checks,resonances});
```
