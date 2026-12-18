# Two reversed arcs: exact formulas and a logarithmically sparse Hamilton spectrum

Answer to the next test in [Weil's chorded staircase](./weil-circle-chord-young-wedge-commuting-tournament-shells.md), extending the [neutral middle-gap expansion](./chord-matching-neutral-staircase-hamilton-growth.md). Start with a transitive ordered tournament and reverse exactly two distinct arcs. Labels strictly before or after all marked endpoints can be stripped off: backwards steps never cross those outer cuts, so the outer runs are forced. Unmarked labels between two disjoint backward intervals do not affect the product count.

## Four distinct endpoints

Let ℓ,m,r be the numbers of unmarked labels between four consecutive marked endpoints a<b<c<d. Define A=2^ℓ, B=2^m, C=2^r, I=[ℓ=0], J=[m=0], K=[r=0]. The complete formulas, including adjacent endpoints, are
```
disjoint (a,b),(c,d): (1+A−I)(1+C−K)
crossing (a,c),(b,d):  1+2B(A+C)+2AC·3^m−IC−KA
nested   (a,d),(b,c):  1+B−J+AC(2·3^m+4B−2)
```
The central-gap formulas at ℓ=r=0 and m>0 recover Hadamard's crossing and nesting. At m=0 they also include the correction for reversing adjacent endpoints.

Proof of the finite reduction: prescribe the subset of backward arcs used and their order. They separate a Hamilton path into increasing runs. A chosen arrow h→l forces its head to be the first vertex of the following run and its tail to be the last of the preceding run. Assign the marked endpoints not yet fixed to one of the allowed runs. Each ordinary label in a gap can now be assigned independently to the runs whose boundary interval contains the gap, then it has a unique position within its run. The one correction is that an unused reversed arc cannot appear in the old forward direction. Inclusion–exclusion asks whether both endpoints occur in the same run consecutively, which excludes that run for all intervening labels. This gives a small fixed expansion; the replay below computes all its coefficients without enumerating tournaments. A separate Hamilton subset-DP agreed on all 192 four-endpoint tests with ℓ,m,r from 0 to 3.

## When the arcs share an endpoint

Use a<b<c with gaps ℓ,r and the same definitions A,C,I,K:
```
low fan (a,b),(a,c): 1−I−K+A+(2A−1)C
high fan: reverse the low-fan gaps
chain   (a,b),(b,c): (1−I)(1−K)+A+C+AC
```
In the low fan both reversed arrows enter a, so cannot both occur. Using b→a gives A−K ways (the forbidden forward a→c is possible only with r=0 and no label assigned after a within [a,c]). Using c→a gives 2AC−C because only a→b can be forbidden. The strictly forward path contributes 1−I. In the chain, both backward arrows can be used only consecutively as c→b→a, with AC free assignments. The two single-backward-arc cases contribute A and C respectively.

## Entire two-reversal spectra: Θ((log X)^3) distinct counts up to X

Upper bound: in the crossing and nested formulas every gap is O(log X) when H≤X, since the positive AC3^m term dominates the small corrections. For disjoint and shared-endpoint cases only two gaps affect the result and both are O(log X). Thus the entire family contributes O((log X)^3) different integers below X, regardless of the order of the surrounding tournament.

Lower bound: restrict to crossing setups with 0≤m<ℓ<r. Subtract 1 and take the binary valuation of H−1; it is m+ℓ+1. Divide by that power of two to get
```
Q=1+2^(r−ℓ)+2^(r−m)·3^m.
```
The binary valuation of Q−1 recovers r−ℓ. Dividing Q−1 by that power of two and subtracting 1 yields 2^(ℓ−m)3^m, which recovers m and ℓ, hence r. So these triples are injected into their Hamilton counts. Choosing r up to a sufficiently small constant times log X gives Ω((log X)^3), proving the order sharp. In particular bounded two-cell perturbations alone cannot prove cofinite Chan–Pak coverage.

The named block register here connects [the two square-seam frontier](./cauchy-two-square-seam-hamilton-frontier.md), [the signed two-seam compiler](https://github.com/eliottcassidy2000/abstract-structures/blob/98d348751e1af2dda8af47808677765b32e2b40c/abstract-concepts/chord-two-seam-signed-block-compiler.md), and [fixed-prime versus free-prime tournament reads](./chord-fixed-circle-determinant-universality-and-fixed-prime-cap.md). Their common requirement is identifying which marked endpoints participate, not simply counting marks.

```js
const formulas=(()=>{
function formula(E){
 let ans=new Map();
 const add=(c,w)=>{const k=w.join(',');ans.set(k,(ans.get(k)||0)+c);}
 for(const order of [[],[0],[1],[0,1],[1,0]]){
  const z=order.length+1,lo=[-1,...order.map(i=>E[i][0])],hi=[...order.map(i=>E[i][1]),4];
  if(lo.some((x,j)=>x>=hi[j]))continue;
  const S=Array(4).fill(-1);
  order.forEach((i,j)=>{S[E[i][1]]=j;S[E[i][0]]=j+1});
  function assign(i){
   if(i<4&&S[i]>=0){assign(i+1);return}
   if(i<4){for(let j=0;j<z;j++)if(lo[j]<i&&i<hi[j]){S[i]=j;assign(i+1);S[i]=-1}return}
   const bad=E.filter(([a,b],k)=>!order.includes(k)&&S[a]===S[b]&&!S.some((r,t)=>t>a&&t<b&&r===S[a]));
   for(let t=0;t<1<<bad.length;t++){
    let bases=[],sgn=1;
    for(let j=0;j<bad.length;j++)if(t>>j&1)sgn=-sgn;
    for(let h=0;h<3;h++){let n=0;
     for(let j=0;j<z;j++)if(lo[j]<=h&&hi[j]>=h+1&&!bad.some(([a,b],k)=>(t>>k&1)&&S[a]===j&&a<=h&&b>=h+1))n++;
     bases.push(n);
    }
    add(sgn,bases);
   }
  }
  assign(0);
 }
 return [...ans].filter(([_,c])=>c).map(([k,c])=>[k.split(',').map(Number),c]).sort();
}
return {d:formula([[0,1],[2,3]]),c:formula([[0,2],[1,3]]),n:formula([[0,3],[1,2]])};})();
function H(l,m,r,k){
 const a=0,b=l+1,c=b+m+1,d=c+r+1,n=d+1;
 const E={d:[[a,b],[c,d]],c:[[a,c],[b,d]],n:[[a,d],[b,c]]}[k];
 const f=Array.from({length:1<<n},()=>new Uint32Array(n));
 for(let i=0;i<n;i++)f[1<<i][i]=1;
 for(let s=1;s<f.length;s++)for(let i=0;i<n;i++)if(f[s][i])
  for(let j=0;j<n;j++)if(!(s>>j&1)&&((i<j)!==E.some(([u,v])=>Math.min(i,j)===u&&Math.max(i,j)===v)))
   f[s|1<<j][j]+=f[s][i];
 return f.at(-1).reduce((s,a)=>s+a,0);
}
for(let l=0;l<4;l++)for(let m=0;m<4;m++)for(let r=0;r<4;r++)for(let k of 'dcn'){
 const v=formulas[k].reduce((s,[[a,b,c],x])=>s+x*a**l*b**m*c**r,0);
 if(v!==H(l,m,r,k))throw Error('wrong path count');
}
```
