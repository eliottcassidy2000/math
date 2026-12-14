# Erdős #151: exact degree-nine rows for retaining only part of the shadow

**Restricted theorem.** At order at least 40 and maximum degree nine, suppose a degree-nine center has seven free neighbors. It suffices that *some three* of those seven have a combined exterior shadow of size at most seven, with no restriction on the other four. With five free neighbors, it suffices that some two have combined shadow at most three. These improve the [selective-shadow cut](https://github.com/eliottcassidy2000/math/blob/e678e9a89f1e6951f186996566d2c8e3b1e0bcf0/research/erdos151_selective_shadow_cut_20261214.md), which gave shadow sizes five and two respectively in those examples. The entire shadow can be larger than the [all-retained thresholds](https://github.com/eliottcassidy2000/each-problem/blob/940a9148bc983ab49db263f3c8a3618557cfb822/erdos-151/marked-shadow-distinct-pairs-and-repeat-matching.md). No claim about unrestricted [Erdős #151](https://www.erdosproblems.com/151).

The move is to reuse the exact distinct-pair/repeat-matching certificate, but distinguish isolated active parents from active parents constrained by the link. It combines the cut in the [marked-link atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/c88491acf0c895bd981422ce73bfedd1c0b82c89/concepts/marked-link-extension/README.md) with the original small support ceilings. In ordinary cases those ceilings only see the number of simple parents, not whether their remaining parent contacts came through an isolate.

## Reduction

Let r be the number of link isolates, retain j of them, and take u outsiders avoiding all retained sites. The active link has M=9−j sites, a=r−j isolates, and m=9−r nonisolated sites. Write ℓ for the number of exterior contact slots missing from active parents, relative to capacity 8M−2e with e the link edge count. Thus ℓ is the degree deficit of the active parents plus the number of their contacts to excluded outsiders. A nonnegative lower bound on ℓ is enough.

Under failure, divide active parents into w simple parents (one-contact free mates) and x=M−w others. If i isolates are on the simple side, it has y=w−i nonisolated sites, and the other side has z=x−a+i. Let A,B,G be counts of link edges on the simple side, between sides and on the nonsimple side. Their sums are e and satisfy A≤binomial(y,2), B≤yz, G≤binomial(z,2), and 2A+B≥y, 2G+B≥z. This is the only change in the shape enumeration: substituting w for y would quietly forbid active isolates.

The contact ledger from the [repeat-matching proof](https://github.com/eliottcassidy2000/each-problem/blob/940a9148bc983ab49db263f3c8a3618557cfb822/erdos-151/marked-shadow-distinct-pairs-and-repeat-matching.md) now applies literally. Retained isolates cannot meet any of the new vertices. Write L=8M−2e−ℓ and require L≥2u−w. At least T=3u−2w−L outsiders have exactly two contacts. Let h, q, g count their supports on the simple side, across the cut, and on the nonsimple side. At most one support uses a pair meeting a simple parent, and no such support uses a link edge. On the nonsimple side, doubled pairs form a matching and do not use link edges. Each simple mate has spent one contact slot before the support count. Consequently, writing S=7w−2A−B and X=8x−2G−B,
```
h ≤ min(U(w), binomial(w,2)−A, floor(S/2)),
q ≤ min(wx−B, S−2h, X),
g ≤ min(binomial(x,2)+min(floor(x/2),binomial(x,2)−G), floor((X−q)/2)).
```
Here U is the exact upper support table from the cited argument (triangle-free and K₂,₃-free). If these upper bounds never reach T we obtain the safe set. Missing slots can be charged globally without wrongly assuming where they fall in the support partition. Increasing u increases the demand. Although a new larger u can introduce w values, any newly allowed w is absent here when u≥M. In the two headline examples the certified u values 23 and 27 are already above M; equivalently restrict to that many witnesses before proving any swap.

## Replay

Each row lists the least certified u for j=0,...,r, giving three columns at each j for lower loss bounds ℓ=0,1,2. These are thresholds of this necessary-condition ledger, not extremal counterexamples.
```js
const C=n=>n*(n-1)/2,U=[0,0,1,2,4,5,7,9,12,14];
function residual(r,j,u,loss=0,first=false){
 const M=9-j, a=r-j,m=9-r,R=[];
 for(let e=Math.ceil(m/2);e<=C(m);e++)for(let w=0;w<=Math.min(M,u);w++){
  const x=M-w,L=8*M-2*e-loss,T=Math.max(0,3*u-2*w-L);
  if(L<2*u-w)continue;
  for(let i=Math.max(0,a-x);i<=Math.min(w,a);i++){
   const y=w-i,z=x-a+i;
   for(let A=0;A<=Math.min(e,C(y));A++)for(let B=0;B<=Math.min(e-A,y*z);B++){
    const G=e-A-B;if(G>C(z)||2*A+B<y||2*G+B<z)continue;
    const S=7*w-2*A-B,X=8*x-2*G-B;
    for(let h=0;h<=Math.min(U[w],C(w)-A,Math.floor(S/2));h++)
    for(let q=0;q<=Math.min(w*x-B,S-2*h,X);q++){
     const g=Math.min(C(x)+Math.min(Math.floor(x/2),C(x)-G),Math.floor((X-q)/2));
     if(h+q+g>=T){R.push([e,w,i,A,B,G,h,q,g,T]);if(first)return R;}
    }
   }
  }
 }return R;
}
const rows = [0,1,2,3,4,5,6,7,9].map(r =>
  Array.from({length:r+1},(_,j)=>Array.from({length:3},(_,loss)=>{
   let last=-1;
   for(let u=0;u<=40;u++)if(residual(r,j,u,loss,true).length)last=u;
   return last+1;
  }))
);
if(JSON.stringify(rows)!==JSON.stringify([
 [[34,34,33]],
 [[35,35,34],[31,30,30]],
 [[35,35,34],[31,30,30],[26,26,25]],
 [[36,36,35],[32,31,31],[27,26,26],[22,21,21]],
 [[36,36,35],[32,31,31],[27,26,26],[22,21,21],[17,17,16]],
 [[37,37,36],[33,32,32],[27,27,27],[23,22,22],[18,18,17],[14,14,13]],
 [[37,37,36],[33,32,32],[27,27,27],[23,22,22],[18,18,17],[14,14,13],[10,9,9]],
 [[38,37,37],[33,33,33],[28,28,27],[23,23,23],[19,18,18],[15,14,14],[11,10,10],[7,6,6]],
 [[39,38,38],[34,34,33],[29,28,28],[24,24,23],[19,19,19],[15,15,15],[11,11,11],[8,7,7],[4,4,3],[1,0,0]]
]))throw Error('selective ledger');
console.log(rows);
```

As a check, the fully retained last entry of each row with m≥2 recovers the all-retained shadow table. At order 40 we have u=30−B(J), so (r,j)=(7,3) uses u≥23 and (5,2) uses u≥27. The test compares these capacities with *the chosen* union of outsiders, not the union for all free neighbors.
