# The chess opening line budget is 14, 20, 26, 30 at distances one through four

Between the [clean 14-line bank](https://github.com/eliottcassidy2000/math/blob/48379446b1411b1e06ba4a9a609b41f8309bd924/research/chess-two-ply-raw-line-parities-optimal-fixed-adaptive.md) and the [30-line distance-four bank](https://github.com/eliottcassidy2000/math/blob/b3aadf43d1be62b539b32ea37ac6c4cd788e42c7/research/gauss-chess-two-ply-line-bank-distance-four.md), the two missing optima are **20 distinct physical lines at distance two** and **26 at distance three**. These handle one erasure and one wrong reply respectively; 26 also handles two erasures.

Use the same zero-based labels: ranks y, files 8+x, rising diagonal labels 16+x+y, and other diagonal labels 38+y−x. An optimal distance-two bank (line labels) is
```
0 1 2 6 19 20 21 22 23 24 25 26 27 33 34 35 36 37 38 42
```
For distance three an optimal bank is
```
0 2 6 9 18 19 20 21 22 23 24 25 27 28 29 32 33 34 36 37 38 39 40 41 42 43
```

The search keeps **both** copies of physical lines even when their clean partitions are equivalent: a duplicate column can add distance. From the 36,354 distinct nonzero pair-difference masks, discard a mask containing another mask. All masks initially require the same number d of hits, so the stronger subset requirement implies the larger one. There remain 6,280 clauses. At a search node, drop satisfied clauses and subtract used hits from remaining demands. If any demand cannot be met by the surviving probes, reject it. Any disjoint subfamily charges the sum of its remaining demands as a lower bound. To branch on a clause with demand r, guess its first r selected columns in numeric order, exclude skipped smaller columns, and leave later columns available. This partitions all possible completions under that clause. The verifier rejects budgets 19 and 25 and checks the two displayed witnesses against the full pair differences. No move-history or fortress claim follows.

## Standalone Node.js replay
```js
const M=[];
for(let x=0;x<8;x++)for(const y of [2,3])M.push([[x,1],[x,y]]);
for(const x of [1,6])for(const u of [x-1,x+1])M.push([[x,0],[u,2]]);
const sig=([x,y])=>[y,8+x,16+x+y,38+y-x].reduce((a,b)=>a^(1n<<BigInt(b)),0n);
const one=(m,rev)=>m.reduce((a,[x,y])=>a^sig([x,rev?7-y:y]),0n);
const W=M.flatMap(m=>M.map(n=>one(m,0)^one(n,1)));

function wt(n){let k=0;for(;n;n&=n-1n)k++;return k;}
const A=new Set();for(let i=0;i<400;i++)for(let j=0;j<i;j++)A.add(W[i]^W[j]);
const B=[...A].sort((a,b)=>wt(a)-wt(b)),T=[];
for(const x of B)if(!T.some(y=>(x&y)===y))T.push(x);
let avail=T.reduce((v,x)=>v|x,0n), best=null,nodes=0;
function solve(ds,allow,selected,b){
 nodes++;
 if(!ds.length){best=selected;return true;}
 if(b===0)return false;
 let choice=0n,demand=0,bestScore=1e20,pack=0n,cost=0;
 for(const [x,r] of ds){
  const y=x&allow,c=wt(y);
  if(c<r||b<r)return false;
  if(!(pack&y)){pack|=y;cost+=r;if(cost>b)return false;}
  let score=r===1?c:r===2?c*(c-1)/2:c*(c-1)*(c-2)/6;
  if(score<bestScore){choice=y;demand=r;bestScore=score;}
 }
 function branch(opts,r,add,drop){
  if(!r){const ds1=[];for(const [x,k] of ds){const t=k-wt(x&add);if(t>0)ds1.push([x,t]);}
   return solve(ds1,allow&~(add|drop),selected|add,b-demand);}
  for(let skipped=drop;wt(opts)>=r;){let y=opts&-opts;opts^=y;if(branch(opts,r-1,add|y,skipped))return true;skipped|=y;}
  return false;
 }
 return branch(choice,demand,0n,0n);
}

for(const [d,b,M] of [[2,20,4939480301639n],[3,26,17554537710149n]]){
  if(wt(M)!==b||Math.min(...[...A].map(x=>wt(x&M)))!==d)throw Error('witness');
  const before=nodes;
  if(solve(T.map(x=>[x,d]),avail,0n,b-1))throw Error('lower bound');
  console.log({distance:d,optimum:b,lowerSearchNodes:nodes-before});
}
```
