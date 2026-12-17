# Exact adversarial shared-scan erasure distance at every dyadic width

The [trusted-base graph correspondence](https://github.com/eliottcassidy2000/math/blob/0f2f332e4d21fda80a156836940774577343d536/research/heraclitus-gilbreath-trusted-scan-code-graph-cuts-arbitrary-erasures.md) translates report erasures into edges missing from a multigraph. Its length-16 census has a simple **exact worst-case law at every length**. For one full lane of length L=2^b, b≥1, let m be the number of shared scans erased, deleting all directed report labels with those tails. The least possible surviving edge min-cut is

    m=0:    2b,
    m≥1:    max(0,b−m+1).

Distance zero here means the remaining reports may not determine the varying coordinates, not that the zero codeword counts as a positive-weight error. The formula is for adversarially placed whole scans; it does not give the best placement or the suffix profile.

## Exact upper witness

In the full graph each vertex has 2b incident report labels, counting the two copies on the antipodal edge, so a singleton cut gives 2b. For m≥1 delete the scan at a vertex x. This removes all b outgoing labels there. The b incoming labels have distinct tails x−2^j, j=0,…,b−1, even though the last antipodal label has the same unordered endpoints as an outgoing one. Erase min(m−1,b) of those incoming tails. The singleton cut at x leaves exactly max(0,b−m+1) labels; add arbitrary other scan erasures if needed. This is a marked placement that concentrates missing information on one physical vertex.

## Lower bound for every cut

Use induction on b, starting with b=1 (two parallel labels, one from each tail). Even and odd vertices each induce the same graph at width L/2, with scan erasures inherited in that parity class. Labels of shift 1 are the only labels between the two classes and are counted separately.

First take m=0. If the cut splits both parity classes, their internal cuts contribute at least 4(b−1)≥2b for b≥2. If it splits only one class, that class contributes at least 2(b−1). A vertex of the split class opposite the unsplit class has two shift-one crossing labels, one incoming and one outgoing. Finally if neither class is split, the nontrivial cut separates evens from odds, crossing all L shift-one labels. This proves the full-bank bound.

Now take 1≤m≤b; larger m have lower bound zero. If the cut splits a parity class that contains at most m−1 of the erased scans, its internal min-cut alone contributes at least b−m+1 by induction. This includes the case of no erasures in that class, when its min-cut is 2(b−1). Thus the only remaining split case is a cut that splits the class containing **all** erased scans and leaves the other class unsplit. The split class contributes at least b−m. A vertex there on the opposite side from the unsplit class still has its *incoming* shift-one label, since the tail in the other parity is not erased. That supplies the extra one. If neither class splits, all L−m surviving shift-one labels cross, and L−m≥b−m+1. These cases prove the adversarial bound.

## Report consequence

With the base trusted, any one surviving wrong answer is correctable after up to b−2 arbitrary shared-scan erasures (when b≥2). More generally after m≥1 arbitrary erasures the uniform t-error condition is m≤b−2t, since distance at least 2t+1 is needed. At b=4 two arbitrary erasures are safe for one error, while a designed set of five can also be safe, as in the pinned length-16 census. The difference is a guarantee over placements rather than the rank effect of missing prime drivers.

## Replay

Checks all 65,812 erased sets at widths 2,4,8,16 against exact multigraph min-cut; the induction above is independent of this finite enumeration.

```js
console.log((()=>{
function graph(L,E){
 const A=Array.from({length:L},()=>new Int16Array(L));
 for(let j=0;j<L;j++)if(!(E>>j&1))for(let v=1;v<L;v*=2){let k=(j+v)%L;A[j][k]++;A[k][j]++;}
 return A;
}
function cut(A){
 const H=A.map(r=>Int16Array.from(r)),U=H.map((_,i)=>i);let ans=Infinity;
 for(;U.length>1;){
  const seen=new Uint8Array(H.length),W=new Int16Array(H.length);
  let prev=-1;
  for(let j=0;j<U.length;j++){
   let s=-1;for(const h of U) if(!seen[h]&&(s<0||W[h]>W[s]))s=h;
   seen[s]=1;
   if(j===U.length-1){ans=Math.min(ans,W[s]);if(!ans)return 0;
    for(const h of U)if(h!==s&&h!==prev)H[prev][h]=H[h][prev]=H[prev][h]+H[s][h];
    U.splice(U.indexOf(s),1);
   }else for(const h of U)if(!seen[h])W[h]+=H[s][h];
   prev=s;
  }
 }
 return ans;
}
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};

function lower(n,m){let b=Math.log2(n);return m?Math.max(0,b-m+1):2*b}
let count=0;
for(const n of [2,4,8,16]){
 const g=new Array(n+1).fill(Infinity);
 for(let e=0;e<1<<n;e++){
  const m=pop(e),d=cut(graph(n,e));
  if(d<lower(n,m))throw Error([n,e,d,lower(n,m)]);
  g[m]=Math.min(g[m],d);count++;
 }
 if(g.some((d,m)=>d!==lower(n,m)))throw Error([n,g]);
}
return count;
})())
```
