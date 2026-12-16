# Mask 584 still forces the radius cliff when the cut bound has slack

Extend the [tight multiple-of-eight radius certificate](https://github.com/eliottcassidy2000/math/blob/df3e6c7dad273d049e53f6d85cfee9536bba94c1/research/collatz-thirty-wrap-mask-584-forced-radius-cliff.md) to optimal banks with nonzero rounding slack. On the same fixed 30-wrap absolute-incidence board, let n be the number of physical products, d the required distance, and S=8n−37d. If x counts products with mask 584, then

    8x ≥ 3d−S.

Thus the near-tight bank cannot trade away that mask by moving the other masks, except by spending the actual slack. This determines the **exact minimum radius at optimum length** for every even d between 44 and 142 other than d≡2 mod 8. In particular the last even distance attaining the cell-count bound in the common centered square is **142**, with **657** cells at exact radius **6,521,561**. At 144 the necessary stock is 54, but only 53 such distinct products fit in that centered square. All larger even targets are excluded at their optimum length as well. This does not obstruct a longer bank at that radius or a different board.

Here the radius is the maximum coordinate across selected factored products in a common origin-centered crop on the positive-coordinate side, with radius at most floor(min(m)/2) for the centered-square claim. The wrap cap is imposed on selected products, not on every cell in the enclosing square. Reordering factors does not count as a second product.

## Charge the rounding slack

Write W for the positive 37-weight cut certificate and H for the signed 3-weight mask-isolating certificate in the linked proof. For a mask a their cut weights are W(a), H(a). Exact integer checking gives two extra inequalities on the *whole* mask alphabet, not just the weight-eight masks:

    H(a) ≤ 8·1_{a=584} + (8−W(a)),   H_v ≥ −W_v for every cut v.

For code cut distance D_v=d+δ_v, the slack has the exact decomposition

    S = Σ_v W_v δ_v + Σ_reads (8−W(a)).

The signed weighted distance is ≥3d−Σ W_v δ_v by the second inequality, and ≤8x+Σ (8−W(a)) by the first. This proves the charge formula. In particular the sparse triple's 32 forced copies of mask 36 at d=64 can already be realized by radius 21,937; the cliff at 89,443 is instead caused by the 24 mandatory copies of mask 584.

For optimal even length n=ceil(37d/8), the mask-584 quota is ceil((3d−S)/8), which increases by 3 every eight distances. Factor every eligible integer product as close to the square root as possible; each product has some factorization inside radius R exactly when this closest factorization fits. The quota-order statistic is the radius lower bound. To realize it, refactor the established even-distance seeds plus the distance-eight increment, using fresh products. The replay checks equality for all stated distances, including the last feasible even target. At residues 2 mod 8 the present lower bound allows one fewer mask 584 than that repeated witness uses, so it does not determine their smaller radii.

```js
const orders=[15277353,29165865,36110121,18749481,15908649,19696425,27271977,42423081,22221609,49998633], palette=[1,257,3,5,9,2,18,10,530,258,386,4,36,260,8,520,72,584,16,144,80,208,48,32,96,64,128,256,768,512], weights=[[783,2],[1,4],[8,2],[2,1],[256,3],[960,1],[383,1],[32,3],[4,3],[146,3],[64,2],[72,1],[128,4],[16,1],[36,1],[512,3],[520,1],[895,1]];
const bases=new Map([[2,[[5,1],[9,1],[18,1],[530,1],[258,1],[386,1],[4,1],[584,1],[144,1],[48,1],[96,1]]],[4,[[257,1],[3,2],[5,1],[530,1],[386,1],[36,2],[260,1],[8,1],[520,1],[72,1],[584,1],[144,1],[208,1],[48,1],[96,1],[128,1],[768,1]]],[6,[[1,2],[3,2],[5,1],[9,1],[10,1],[530,1],[386,2],[36,3],[260,2],[520,1],[72,1],[584,2],[208,3],[48,2],[32,1],[128,1],[768,2]]],[8,[[1,1],[3,2],[5,3],[9,2],[2,1],[530,1],[386,4],[36,4],[260,1],[8,1],[520,1],[72,1],[584,3],[144,1],[80,1],[208,2],[48,3],[96,1],[128,1],[768,3]]],[10,[[1,1],[257,1],[3,3],[5,3],[9,2],[2,1],[10,1],[530,1],[386,4],[36,5],[260,2],[8,2],[520,2],[72,1],[584,4],[144,1],[208,4],[48,4],[96,1],[128,1],[768,3]]]]);
const parity=x=>{x^=x>>8; x^=x>>4; x^=x>>2; x^=x>>1; return x&1;};
const at=p=>orders.reduce((s,m,i)=>s|((p%(m+12)^p%m)&1)<<i,0);
const pool=new Map();
for(const m of orders)for(let j=1;j<=30;j++)for(let p=j*m;p<j*(m+12)&&p<31*Math.min(...orders);p++){
 const a=at(p);
 if(!pool.has(a))pool.set(a,new Set());
 pool.get(a).add(p);
}
if(pool.size!==palette.length||palette.some(a=>!pool.has(a))||
 weights.reduce((s,[v,w])=>s+w,0)!==37||
 palette.some(a=>weights.reduce((s,[v,w])=>s+w*parity(a&v),0)>8))
 throw Error("bad lower certificate");
const increment=new Map(bases.get(8)), factors=new Map();
for(const [a,S] of pool){
 const z=[];
 for(const p of S){let x=Math.floor(Math.sqrt(p));while(p%x!==0)x--;z.push([x,p/x,a]);}
 z.sort((u,v)=>u[1]-v[1]||u[0]-v[0]);factors.set(a,z);
}
const H=[[783,-2],[8,2],[2,-1],[256,1],[960,-1],[383,-1],[32,1],[4,1],[146,1],[64,2],[72,-1],[16,-1],[36,-1],[512,1],[520,-1],[895,3]];
const h=v=>H.find(([w])=>v===w)?.[1]??0;
const cut=(a,L)=>L.reduce((s,[v,w])=>s+w*parity(a&v),0);
if(H.reduce((s,[v,w])=>s+w,0)!==3||weights.some(([v,w])=>h(v)<-w))
 throw Error("distance charge");
if(palette.some(a=>cut(a,H)>8*Number(a===584)+8-cut(a,weights)))
 throw Error("cell charge");
const C=factors.get(584),radius=(a,k)=>factors.get(a)[k-1]?.[1]??Infinity;
if(C.length!==72||C.filter(z=>z[1]<=Math.floor(orders[0]/2)).length!==53)
 throw Error("stock");
const checks=[];
for(let d=44;d<=142;d+=2){
 if(d%8===2)continue;
 const n=Math.ceil(37*d/8), S=8*n-37*d;
 const low=radius(584,Math.ceil((3*d-S)/8));
 const b=d%8||8, rows=new Map(bases.get(b));
 for(const [a,k] of increment)rows.set(a,(rows.get(a)??0)+(d-b)*k/8);
 const high=Math.max(...[...rows].map(([a,k])=>radius(a,k)));
 if(low!==high||high>Math.floor(orders[0]/2))throw Error("radius");
 if([...rows.values()].reduce((s,k)=>s+k,0)!==n)throw Error("cell count");
 for(let v=1;v<1024;v++)if([...rows].reduce((s,[a,k])=>s+k*parity(a&v),0)<d)
   throw Error("distance");
 checks.push([d,n,high]);
}
if(checks.at(-1).join()!=="142,657,6521561")throw Error("final distance");
for(let d=144;d<=150;d+=2){
 const n=Math.ceil(37*d/8);if(Math.ceil((3*d-(8*n-37*d))/8)<=53)throw Error("ceiling");
}
// Larger even d add 8 at a time, increasing the quota by exactly 3.
```
