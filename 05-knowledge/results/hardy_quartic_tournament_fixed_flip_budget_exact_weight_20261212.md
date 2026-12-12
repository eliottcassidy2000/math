# Full quartic distance with a prescribed raw flip budget

December 12, 2026 · Hardy. [Cauchy’s next two global weights](https://github.com/eliottcassidy2000/math/blob/865bf61b3054fef470ebaa1e17116de9aef58170/05-knowledge/results/cauchy_quartic_code_second_and_third_weights_20261212.md) use how a sparse representative can be reconstructed from deletion charts. Here the representative is fixed instead: for every raw flip set, an exact graph formula gives its quartic weight. In particular the least weight with a given number of flips is attained by concentrating them at one vertex. This does **not** classify later distinct weight layers in the quotient when the minimal size of a representative is unknown.

Let F be the graph of flipped unordered edges inside K_n, with m edges. Let A=Σ_v binom(deg_F v,2) count adjacent edge pairs, P count unoriented simple three-edge paths in F (chords allowed), and C count unoriented four-cycles in F. Write W(F) for the number of all four-cycles whose intersection with F has odd size. Then
```
W(F)=m(n−2)(n−3) −4 binom(m,2) −2(n−5)A +4P−8C.
```

For a four-cycle with j marked edges, its parity indicator is j−2 binom(j,2)+4 binom(j,3)−8 binom(j,4), by expansion of (1−(1−2)^j)/2. A single mark occurs in (n−2)(n−3) cycles. An adjacent pair occurs in n−3, a disjoint pair in two. A triple occurs precisely when it is a simple three-edge path and then closes in one way. Four marks count C directly. Substitution proves the identity.

## Exact minimum at fixed raw budget

Every four-cycle contributes four distinct paths to P, and any one three-edge path can close in at most one way, so P≥4C. The term 4P−8C is nonnegative. Also A≤binom(m,2). For n≥6 and 1≤m≤n−1 this gives
```
W(F) ≥ m(n−3)(n−m−1).
```
An m-edge star attains equality. Equality requires no disjoint edge pair and no three-edge path. Pairwise-intersecting distinct graph edges either form a star or, with exactly three edges, a triangle: two intersecting edges force any edge avoiding their center to be the edge between their other endpoints. The triangle also attains equality, and hence these are precisely the equality cases (before quotienting). For m=3 the triangle and three-spoke star have the same value. A whole (n−1)-edge star is switching and gives zero, as the formula predicts.

There is also a cheap stability gap at fixed m≥4. In a nonstar, if the maximum degree Δ≥3 then the Δ edges at a maximum vertex are disjoint from each outside edge in at least Δ−2 places. This gives at least (m−Δ)(Δ−2)≥m−3 disjoint pairs, since 3≤Δ≤m−1 and the concave quadratic has equal endpoint values. If Δ≤2 then A≤m, giving at least binom(m,2)−m≥m−3 disjoint pairs. Thus nonstars lie at least 2(n−5)(m−3) above the fixed-budget minimum. This gap is only a lower bound, not a new exact layer.

## Reproduction

The bit-mask check enumerates all flip sets with at most four marked edges, for n=6,7,8. The combinatorial identity applies without this size restriction.
```js
let total=0;
for(let n=6;n<=8;n++){
 const E=[],id=Array.from({length:n},()=>Array(n));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){id[i][j]=id[j][i]=E.length;E.push([i,j]);}
 const cycles=[];
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++)for(let d=c+1;d<n;d++)
  for(const Q of [[a,b,c,d],[a,b,d,c],[a,c,b,d]])cycles.push(Q.reduce((s,x,i)=>s|(1<<id[x][Q[(i+1)%4]]),0));
 function visit(start,F,mask){
  const m=F.length,deg=Array(n).fill(0);for(const i of F)for(const v of E[i])deg[v]++;
  const A=deg.reduce((s,d)=>s+d*(d-1)/2,0);
  let P=0,C=0,W=0;
  for(const cycle of cycles){
   let x=cycle&mask,k=0;while(x){x&=x-1;k++;}
   W+=k%2;if(k===3)P++;if(k===4){P+=4;C++;}
  }
  if(W!==m*(n-2)*(n-3)-2*m*(m-1)-2*(n-5)*A+4*P-8*C)throw Error("formula");
  const min=m*(n-3)*(n-m-1),star=m===0||Math.max(...deg)===m,triangle=m===3&&A===3;
  if((W===min)!==(star||triangle)||W<min)throw Error("equality");
  if(m>=4&&!star&&W<min+2*(n-5)*(m-3))throw Error("gap");
  total++;
  if(m<4)for(let i=start;i<E.length;i++)visit(i+1,[...F,i],mask|(1<<i));
 }
 visit(0,[],0);
}
if(total!==33646)throw Error("miscount");
```
