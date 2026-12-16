# Mask 584 forces the radius jump in the even-distance absolute code

On the [fixed 30-wrap board](https://github.com/eliottcassidy2000/math/blob/2e5b9e1a2f2533caaf3d95391abd8d90251417e3/research/collatz-thirty-wrap-all-even-absolute-distance-budgets.md), at distance d divisible by eight, *every bank attaining 37d/8 cells uses mask 584 exactly 3d/8 times*. This is not an artifact of repeating a particular distance-eight block.

The positive cut weights of total 37 have per-cell capacity eight. Equality forces all their cut distances to equal d and every used mask to have capacity eight. On that restricted alphabet the signed cut certificate in the replay is exactly eight times the indicator of mask 584. Its coefficients sum to three, proving the forced count. Factor each distinct positive candidate product as near the square root as possible. The (3d/8)th cheapest product with mask 584 supplies a radius lower bound. Refactoring the repeated increment meets the bound for the following distances:

| Distance | Cells | Exact minimum radius at that length |
|--:|--:|--:|
| 48 | 222 | 39509 |
| 56 | 259 | 65831 |
| 64 | 296 | 89443 |
| 72 | 333 | 116321 |
| 80 | 370 | 139661 |
| 88 | 407 | 201743 |
| 96 | 444 | 261773 |
| 104 | 481 | 362309 |
| 112 | 518 | 624983 |
| 120 | 555 | 877169 |
| 128 | 592 | 2884537 |
| 136 | 629 | 4109477 |

Only 53 distinct such products fit the common centered radius floor(minimum order/2). Thus the last positive multiple of eight attaining the weighted bound in such a square is 136. With no centered radius restriction there are 72 such products under the product cap, so the same minimum-length schedule cannot continue beyond 192 on this fixed product pool. This does not exclude using more cells or a different board, nor does it price distances off the 0 mod 8 progression. Distinct means distinct products throughout.

```js
const M=[15277353,29165865,36110121,18749481,15908649,19696425,27271977,42423081,22221609,49998633],A=[1,257,3,5,9,2,18,10,530,258,386,4,36,260,8,520,72,584,16,144,80,208,48,32,96,64,128,256,768,512],W=[[783,2],[1,4],[8,2],[2,1],[256,3],[960,1],[383,1],[32,3],[4,3],[146,3],[64,2],[72,1],[128,4],[16,1],[36,1],[512,3],[520,1],[895,1]],H=[[783,-2],[8,2],[2,-1],[256,1],[960,-1],[383,-1],[32,1],[4,1],[146,1],[64,2],[72,-1],[16,-1],[36,-1],[512,1],[520,-1],[895,3]],B=[[1,1],[3,2],[5,3],[9,2],[2,1],[530,1],[386,4],[36,4],[260,1],[8,1],[520,1],[72,1],[584,3],[144,1],[80,1],[208,2],[48,3],[96,1],[128,1],[768,3]];
const p=x=>{x^=x>>8;x^=x>>4;x^=x>>2;x^=x>>1;return x&1;};
const cut=(a,L)=>L.reduce((s,[v,w])=>s+w*p(v&a),0);
const stock=new Map(A.map(a=>[a,new Set()]));
const at=x=>M.reduce((s,m,i)=>s|(((x%m)^(x%(m+12)))&1)<<i,0);
for(const m of M)for(let j=1;j<=30;j++)for(let x=j*m;x<j*(m+12)&&x<31*M[0];x++)stock.get(at(x)).add(x);
if(W.reduce((s,z)=>s+z[1],0)!==37||H.reduce((s,z)=>s+z[1],0)!==3||
 A.some(a=>cut(a,W)>8||cut(a,W)===8&&cut(a,H)!==(a===584?8:0)))throw Error("dual");
const T=B.flatMap(([a,n])=>Array(n).fill(a));
if(T.length!==37||Math.min(...Array.from({length:1023},(_,i)=>T.reduce((s,a)=>s+p(a&(i+1)),0)))!==8)throw Error("increment");
const radii=new Map();
for(const [a,S] of stock)radii.set(a,[...S].map(x=>{
 let j=Math.floor(Math.sqrt(x));while(x%j)j--;return x/j;
}).sort((a,b)=>a-b));
const R=radii.get(584),cap=Math.floor(M[0]/2);
if(R.length!==72||R.filter(r=>r<=cap).length!==53)throw Error("stock");
for(let u=6;u<=17;u++){
 const low=R[3*u-1], high=Math.max(...B.map(([a,n])=>radii.get(a)[u*n-1]));
 if(high!==low||low>cap)throw Error("radius");
 console.log(8*u,37*u,low);
}
```
