# The (13,16,33) Schläfli page cannot improve 648

The [shared-hole screen](https://github.com/eliottcassidy2000/math/blob/6f37971f867fc60b9483fb95986272a1e45b23dc/research/erdos600-order62-shared-hole-reference-excludes-size34.md) leaves two isolated (33)-head pages. The ((13,16,33)) page is now excluded: it has at most **648 edges**. The remaining ((14,15,33)) page is not excluded here.

## Charge high-width links to eligible columns

Keep the earlier notation for the board of actual edges and the reference head link: (x) board edges, (H=ab-x) holes, and ((U,V,E,J)) reference dimensions, edge count and hole count. For each head link of dimensions ((u,v)), count its columns with weight (mathbf1_{uge5}+mathbf1_{uge7}). If a column has (h) holes on the actual (a)-row board, a link containing it can use at most two actual edges there. For (uge5) it therefore needs (hge3), and for (uge7) it needs (hge5). Across the whole page that column can occur in at most (min(c,2(a-h))) head links, since each of its actual edges can appear in at most two links. So an upper bound for the weighted column incidences is
```
  max sum_j (1[h_j>=3]+1[h_j>=5]) min(c,2(a-h_j)),
      0<=h_j<=a,   sum_j h_j=H.
```
This is an integer knapsack on the hole histogram, not a sum of separate maxima at the two cutoffs. Subtract the reference contribution. Combine the residual budget with the previous overlapping-reference reuse budget and the ordinary triangle budget. The replay uses their linear combination and the same integer-priced concave hull as the prior certificate.

The full original filter returns three undecided records for this page, all with (x=131). The extra price bounds the records ((8,9,11),(9,8,11),(9,9,12)) by **645, 645, 648**, respectively. There is no overflow to another host triangle because the preceding reduction already forces the candidate page to be isolated.

## Replay

In the pinned original verifier replace the early return `if(possible)return ...` inside `anchored` with `if(possible)records.push([a,b,c,x,U,V,E,J]);`, declare `const records=[]` and run `anchored(13,16,33,648)` instead of the old final checks. Keep `upperHull` from that verifier. Then append:
```js
const got=[];
for(const [a,b,c,x,U,V,E,J] of records){
 const H=a*b-x;
 let A=Array(H+1).fill(-1e9);A[0]=0;
 for(let i=0;i<b;i++){
  const B=A.map(()=>-1e9);
  for(let j=0;j<=H;j++)if(A[j]>=0)for(let h=0;h<=a&&j+h<=H;h++)
   B[j+h]=Math.max(B[j+h],A[j]+((h>=3)+(h>=5))*Math.min(c,2*(a-h)));
  A=B;
 }
 const charge=(u,v)=>((u>=5)+(u>=7))*v;
 const budget=A[H]-charge(U,V),w=+(U===9&&V===9);
 const R=Array(2*a+1).fill(-1e9);R[0]=0;
 for(let u=1;u<=a;u++)for(let v=1;v<=b;v++)for(let e=Math.max(u,v,u*v-H);e<=Math.min(u*v,2*Math.min(u,v));e++){
  const h=u*v-e;if(h>J)continue;
  const i=Math.min(U,Math.floor((H-h)/(V-2))),j=Math.min(V,Math.floor((H-h)/(U-2)));
  if(U-u>i||V-v>j)continue;
  const z=Math.max(0,E-i-j-Math.min(i,E-U)-Math.min(j,E-V));
  R[e]=Math.max(R[e],4*(u+v)-charge(u,v)-w*z);
 }
 got.push([x,U,V,E,x+U+V+Math.floor((budget+w*E+upperHull(c-1,2*x-E,R))/4)]);
}
if(JSON.stringify(got)!=="[[131,8,9,11,645],[131,9,8,11,645],[131,9,9,12,648]]")throw Error(JSON.stringify(got));
```
This is a page-local bound in a fixed order-62 host, not a proof of Erdős #600.
