# One wrong sign with exact span and endpoints: a three-mask fault bank

At width seven, trust both outer gaps, the exact ordinary span, and all parity bits. Allow at most one wrong ternary adjacent comparison (so a tie can also be misreported), plus t arbitrary wrong fresh second-bit replies and e flagged erasures. Ordinary gap cap 14, at most two gaps above 8, prime starts above 7. Here first hot always refers to the first positive depth. This is the pinned-both variant of the [wrong-sign audit](https://github.com/eliottcassidy2000/math/blob/c655aa5779edb5ad1c845ab49b7039d92b9fd825/research/gilbreath-width-seven-one-wrong-sign-sharp-boundary-bank.md).

There are 13 admissible received transcripts ambiguous by the first-hot label, and each has exactly two candidate words. The four possible complete second-bit disagreement sets, using zero-based row-major triangle indices, are
```
A = {1,2,7,8,9}
B = {1,3,4,5,8,9,12,13,15,17,18,19,20,21}
C = {1,5,7,8,11,12,14,16,18,19,20,21}
D = {1,5,7,8,11,12}
```
C contains D and can be dropped from the fixed-bank constraints.

Write r=2t+e+1. The exact transcript-selected count is r up to r=5 and impossible from r=6. With a fixed bank, the exact counts are 1,2,4,5,7 for r=1,...,5. These are sharp even on actual consecutive primes: all three necessary masks A, B and D have verified consecutive-prime pairs.

## Why the fixed cover is a triangle

The common marks are {1,8}. Away from this core, the pairwise shared cells are {9} on A–B, {7} on A–D, and {5,12} on B–D, with no cell serving more than two sets. For r>=2 a shortest bank can include both common cells: replacing any selected non-core cell with an omitted common cell does not hurt any constraint. Then at least ceil(3(r−2)/2) further cells are needed. The triangle edge counts attain this for r=3,4. At r=5 include all four pair-shared cells and the A-only cell 2; all three constraints are met. Below are concrete minimum banks:
```
r=1: 1
r=2: 1,8
r=3: 1,5,7,8
```
For r=4 use {1,5,7,8,9}; for r=5 use {1,2,5,7,8,9,12}. The adaptive lower bound follows by following a common transcript for two candidates on any at most 2t+e separating fresh queries, allocating the e erasures and at most t contrary answers to each truth. The upper bound selects r cells in their disagreement set.

Actual minimum-distance pair: starts 275,963 and 21,992,183, with words (3,6,3,6,4,2,4) and (3,4,5,6,4,2,4). They share exact pins, have first hot depths 1 and never, are two signs apart, and differ only on A in the second-bit plane. Trial division below certifies every prime and interloper, including the additional mask witnesses:

| Mask | First prime start | Second prime start |
|---|---:|---:|
| D | 11,396,173 | 56,170,223 |
| C | 497,704,433 | 62,992,577 |
| B | 4,046,443 | 132,424,177 |

```js
const assert=x=>{if(!x)throw Error("audit")};
const out=[],a=[],H=[0],P=[3,5,7];
function add(j,n){
 if(j===7){let x=a.slice(),s="",b=0,k=0,d=0,depth=0;
 while(x.length){for(let i=0;i<x.length;i++){b|=((x[i]>>1)&1)<<k++;if(i+1<x.length)s+=String(1+Math.sign(x[i+1]-x[i]));}
 if(depth&&d===0&&x[0]>1)d=depth;
 x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));depth++;
 }
 out.push({a:a.slice(),H:H.slice(),s,b,d,p:a.map(x=>x%2).join("")});return;}
 for(let g=1;g<=7;g++){if(g>4&&n===2)continue;let u=H.at(-1)+2*g;
 if(P.some(p=>new Set([...H.map(x=>x%p),u%p]).size===p))continue;
 a.push(g);H.push(u);add(j+1,n+(g>4));a.pop();H.pop();}
}
add(0,0);

const masks=new Set();let times=0;
const key=x=>[x.p,x.a[0],x.a.at(-1),x.H.at(-1),x.s].join("|");
const bank=new Map();
for(const x of out)for(let i=-1;i<21;i++)for(let j=0;j<(i<0?1:3);j++){
 if(i>=0&&Number(x.s[i])===j)continue;
 const y=i<0?x.s:x.s.slice(0,i)+j+x.s.slice(i+1);
 const k=key({...x,s:y});if(!bank.has(k))bank.set(k,[]);bank.get(k).push(x);
}
for(const g of bank.values()){
 if(new Set(g.map(x=>x.d)).size<2)continue;
 assert(g.length===2);
 masks.add(g[0].b^g[1].b);times++;
}
assert(times===13);
assert(String([...masks].sort((a,b)=>a-b))==="902,6562,4020642,4109114");
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
const w=[[3,6,3,6,4,2,4],[3,4,5,6,4,2,4]],start=[275963,21992183];
const x=w.map(a=>out.find(x=>String(x.a)===String(a)));
for(let i=0;i<2;i++)for(let j=0;j<=x[i].H.at(-1);j++)
 assert(prime(start[i]+j)===x[i].H.includes(j));
assert(x[0].d!==x[1].d&&(x[0].b^x[1].b)===902);
assert(x[0].s.split("").filter((z,i)=>z!==x[1].s[i]).length===2);
assert(x[0].p===x[1].p&&x[0].a[0]===x[1].a[0]&&x[0].a.at(-1)===x[1].a.at(-1)&&x[0].H.at(-1)===x[1].H.at(-1));

const witnesses = [["6562",[[3,6,3,5,3,4,3],[3,4,3,5,3,6,3],11396173,56170223]],["4020642",[[3,6,3,3,3,4,3],[3,4,3,3,3,6,3],497704433,62992577]],["4109114",[[2,3,7,3,2,1,5],[2,1,3,5,4,3,5],4046443,132424177]]];
for(const [m,[a,b,u,v]] of witnesses){
 const x=out.find(x=>String(x.a)===String(a)),y=out.find(x=>String(x.a)===String(b));
 assert(x.d!==y.d&&(x.b^y.b)===Number(m));
 for(const [z,p] of [[x,u],[y,v]])for(let h=0;h<=z.H.at(-1);h++)assert(prime(p+h)===z.H.includes(h));
 assert(x.s.split("").filter((z,i)=>z!==y.s[i]).length<=2);
 assert(x.p===y.p&&x.a[0]===y.a[0]&&x.a.at(-1)===y.a.at(-1)&&x.H.at(-1)===y.H.at(-1));
}
```
