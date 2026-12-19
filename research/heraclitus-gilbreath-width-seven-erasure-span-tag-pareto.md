# An erased fresh read distinguishes tag coloring from whole-report decoding

Use the [width-seven span-tag model](https://github.com/eliottcassidy2000/math/blob/2786a3e7a8b08dffb4f443e474dcb9359bf8bc19/research/gilbreath-width-seven-four-tag-wrong-sign-and-fresh-lie.md): seven half-gaps in [1,7], at most two above 4, truthful top parity, one arbitrarily wrong ternary sign (ties may be wrong), and a trusted tag of S=sum floor(gap/2), with no endpoint pins. Replace the fresh lie by **one flagged erasure** and keep all other fresh reports truthful. Fresh reads are distinct physical second-bit sites, and are counted including the erased query. The target is the first positive hot depth, or never. Exactly:
- one tag symbol (no side information): impossible even with the full second-bit plane;
- two tag symbols: three fresh queries are necessary and sufficient;
- three or more tag symbols: two fresh queries are necessary and sufficient.

All lower bounds are on actual consecutive primes. Upper bounds cover the 10,146 necessary-wheel words (and actual windows starting above 7). Our witnesses all start above 7. Banks in both constructive rows can be chosen together after the baseline reports; feedback in fresh queries cannot improve the minima.

## Why a graph coloring is not enough at the two-read point

For a given parity, tag and noisy sign log, each unlike-label candidate pair gives a mask of differing second bits. A preselected two-site bank tolerates one erasure iff both sites lie in the intersection of every such mask. This is also necessary for feedback: the first site alone must identify the label if the second answer is erased, so it is globally separating. If the first answer is erased then the second chosen fresh site must also globally separate. No choice conditioned on a successful first report can bypass either requirement.

The pairwise obstruction to correction by all available bits connects spans whose compatible pair can differ at at most one fresh site. That graph is bipartite. Here are four actual edges, each with a distance-one pair and a common noisy sign report (starts identify the listed words):
| Span edge | Consecutive-prime starts | Half-gap words |
|---|---|---|
|6–8|6,547 and 5,069,849|2153132 and 6153132|
|8–10|198,937 and 42,381,839|2153423 and 6153423|
|10–7|32,327 and 14,014,499|7632313 and 1632313|
|7–9|19,331,827 and 4,646,099|2153421 and 6153421|

They force spans 6 and 9 to share a tag in every two-color scheme. Now starts **5,045,057, 83, and 20,725,451** give 1243212, 3421212, 3643212, with spans 6,6,9. All three share a possible noisy sign report and the same parity. Their labels are never, never, and depth 1. The two relevant masks, 129 and 142 in flattened row order, intersect only at mask 128 (depth 1, column 0). Thus two fresh reads cannot tolerate one erasure, even with feedback under the forced two-tag collision. This is a whole-report obstruction, not a new pairwise edge.

With no tag, starts 36,887 and 267,643 give different labels but identical complete second planes under a common possible sign report. At the opposite extreme, the equal-span pair at 1,155,929 and 21,957,961 rules out one fresh query regardless of the number of symbols: that query could be erased.

## Upper certificates

Two tags: tag 1 on S in {7,8,11,12} and 0 elsewhere. Of 1,215 mixed-label reports, each contains a three-site bank hitting every unlike-label mask at least twice. To find one, take a mask of minimum size, enumerate the two selected sites in it, and intersect the masks still hit only once to choose the third. If a mask is unhit after picking the first two, reject that pair. If all masks already share two sites, those sites suffice without a third.

Three tags: tag 1 on {5,9,10}, tag 2 on {6,12,13}, and 0 elsewhere. The 937 mixed-label reports each have at least two sites in the intersection of all their pair masks. Either retained reply then suffices if the other site is erased. A residue mod 3 alone does not achieve this specific two-query guarantee; it leaves 16 wheel reports with intersection below two.

These are exact finite first-hit budgets for noisy translated cones. They neither supply nor test an invariant for the base prime stream anchored at 2.

## Exact replay

```js
const W=[], R=new Map();
function go(w,c,off){
 if(w.length<7){for(let i=1;i<=7;i++){if(c+(i>4)>2)continue;const o=[...off,off.at(-1)+2*i];if([3,5,7].some(p=>o.length>=p&&new Set(o.map(x=>x%p)).size===p))continue;go([...w,i],c+(i>4),o);}return;}
 let a=w,D="",B=0,j=0,hit=-1;
 while(a.length){if(j&&a[0]>1&&hit<0)hit=7-a.length;for(const x of a){B|=((x>>1)&1)<<j;j++;}const d=a.slice(1).map((x,i)=>x-a[i]);D+=d.map(x=>1+Math.sign(x)).join("");a=d.map(Math.abs);}
 const p=w.map(x=>x&1).join(""),S=w.reduce((s,x)=>s+(x>>1),0), id=W.length;W.push({w,S,B,hit});
 function add(d){const key=p+d;if(!R.has(key))R.set(key,[]);R.get(key).push(id);}
 add(D);for(let i=0;i<D.length;i++)for(const c of "012")if(D[i]!==c)add(D.slice(0,i)+c+D.slice(i+1));
}
go([],0,[0]);
const Q=[...R.values()].filter(a=>new Set(a.map(i=>W[i].hit)).size>1).map(a=>a.flatMap((u,i)=>a.slice(i+1).filter(v=>W[u].hit!==W[v].hit).map(v=>[u,v,W[u].B^W[v].B])));
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const all=(1<<28)-1, C=s=>({5:1,6:2,9:1,10:1,12:2,13:2})[s]??0, B=s=>+[7,8,11,12].includes(s);
function three(P){
 if(pop(P.reduce((a,b)=>a&b,all))>=2)return true;
 const m=P.reduce((a,b)=>pop(a)<pop(b)?a:b);
 for(let i=m;i;i&=i-1){const a=i&-i;for(let j=i&(i-1);j;j&=j-1){const b=j&-j;let q=all^a^b;
  for(const x of P){const u=x&(a|b);if(!u){q=0;break;}if(u!==(a|b))q&=x;}if(q)return true;
 }}return false;
}
let K=[0,0];
for(const [j,F] of [C,B].entries())for(const q of Q){
 const A=Array.from({length:j?2:3},()=>[]);
 for(const [u,v,d] of q)if(F(W[u].S)===F(W[v].S))A[F(W[u].S)].push(d);
 for(const P of A)if(P.length){K[j]++;if(j?!three(P):pop(P.reduce((a,b)=>a&b,all))<2)throw Error("upper");}
}
if(W.length!==10146||K.join()!=="937,1215")throw Error(K);
const starts={2153132:6547,6153132:5069849,2153423:198937,6153423:42381839,1632313:14014499,7632313:32327,2153421:19331827,6153421:4646099,1243212:5045057,3421212:83,3643212:20725451,4354323:1155929,6354321:21957961,6163231:36887,2163231:267643};
const prime=p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>=2;};
for(const [w,p] of Object.entries(starts)){let x=p;if(!prime(x))throw x;for(const c of w){const y=x+2*Number(c);for(let z=x+1;z<y;z++)if(prime(z))throw z;if(!prime(y))throw y;x=y;}}
const id=s=>W.findIndex(w=>w.w.join("")===s);
function pair(a,b,d){const u=id(a),v=id(b);if(!Q.some(q=>q.some(([i,j,m])=>((i===u&&j===v)||(i===v&&j===u))&&pop(m)===d)))throw [a,b];return [W[u].S,W[v].S].sort((x,y)=>x-y).join(":");}
const pairs=[["2153132","6153132","6:8"],["2153423","6153423","8:10"],["1632313","7632313","7:10"],["2153421","6153421","7:9"]];
for(const [a,b,k] of pairs)if(pair(a,b,1)!==k)throw k;
if(pair("4354323","6354321",3)!=="10:10"||pair("6163231","2163231",0)!=="7:9")throw Error("lower");
const T=["1243212","3421212","3643212"].map(id);
if(![...R.values()].some(q=>T.every(t=>q.includes(t)))||W[T[0]].S!==6||W[T[1]].S!==6||W[T[2]].S!==9||W[T[0]].hit!==W[T[1]].hit||W[T[1]].hit===W[T[2]].hit||pop((W[T[0]].B^W[T[2]].B)&(W[T[1]].B^W[T[2]].B))!==1)throw Error("triple");
```
