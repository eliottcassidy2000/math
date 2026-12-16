# A lone visible interior flag needs height at least six from half-depth nine

Continue the [interior height barriers](https://github.com/eliottcassidy2000/math/blob/01f5bdef6091ba58cc126102246fe0c5d4dd7f66/research/gilbreath-isolated-visible-flag-interior-local-barriers.md). Use the same model: a nonnegative integer seed of length 2h+1, absolute adjacent differences, and flag F_t(j)=max(0,x_t(j)−x_t(j+1)). Require the only odd flag in rows 0 through h−1 to sit at (h−1,i).

For **every h≥9 and 2≤i≤h−1**, the maximum seed height must be **at least six**. At i=2 the bound is sharp for h=9. At h=8, i=2, the previous height-five lower bound is sharp as well. Both explicit witnesses have an actual unit drop, not just an odd residue. This does not cover the three special addresses 0,1,h, and does not assert growth beyond six.

## Reduce the whole infinite range to thirteen slots

A fold never increases the maximum. If there were a witness of height at most five, take row h−9 and crop to the thirteen consecutive positions beginning at i−2. This is possible since that row has h+10 entries, and i≤h−1. The target is then at local depth eight, local position two. Adjacent difference on a contiguous interval is exactly the restriction of each later row to its forward dependency cone, so cropping neither changes nor hides flags within this small cone. It suffices to exclude this one height-five local target for all thirteen-cell seeds.

The exact replay below builds the local row from left to right. Each appended seed value determines one new entry at each depth, and each now-determined comparison is rejected immediately if its flag has the wrong parity. The search considers every compatible prefix without using extrapolation or a prime assumption. It visits 544,273 accepted extensions and finds no witness. The same replay checks the two explicit full-width seeds:
```
h=8, i=2: 0 3 4 5 1 1 1 1 1 1 5 1 1 1 1 1 1
h=9, i=2: 4 0 5 6 0 0 0 0 0 0 0 2 0 0 0 0 0 0 0
```

The next open step is to prove a hierarchy of local obstructions as the height cap grows, or to construct a single bounded-height interior family at arbitrarily late depth. The two-pulse endpoint family does not do that.

```js

function solve(h,i,H,n){
 const rows=Array.from({length:h},()=>[]);let seen=0,ans=null;
 const dfs=k=>{
  if(k===n){ans=rows[0].slice();return true;}
  for(let z=0;z<=H;z++){
   let cur=z,j=0;
   for(;j<h&&j<=k;j++){
    const a=rows[j].at(-1),pos=rows[j].length-1;
    if(a!==undefined&&Math.max(0,a-cur)%2!==(j===h-1&&pos===i?1:0))break;
    rows[j].push(cur);cur=a===undefined?0:Math.abs(a-cur);
   }
   if(j===Math.min(h,k+1)){seen++;if(dfs(k+1))return true;}
   for(let a=0;a<j;a++)rows[a].pop();
  }
  return false;
 };
 dfs(0);return [ans,seen];
}
const local=solve(9,2,5,13);
if(local[0]!==null || local[1]!==544273)throw Error(JSON.stringify(local));
const seeds=[
 [8,2,[0,3,4,5,1,1,1,1,1,1,5,1,1,1,1,1,1],5],
 [9,2,[4,0,5,6,0,0,0,0,0,0,0,2,0,0,0,0,0,0,0],6]
];
for(const [h,i,seed,H] of seeds){
 if(Math.max(...seed)!==H)throw Error(seed);
 let a=seed;
 for(let t=0;t<h;t++){
  for(let j=0;j+1<a.length;j++){
   const f=Math.max(0,a[j]-a[j+1]);
   if(f%2!==(t===h-1&&j===i?1:0))throw Error([h,t,j,f]);
   if(t===h-1&&j===i&&f!==1)throw Error(f);
  }
  a=a.slice(1).map((x,j)=>Math.abs(x-a[j]));
 }
}
```
