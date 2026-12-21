# An exact mixed witness frontier and a unique one-erasure bank

Fix the same forced-endpoint block and indexed mod-4 word as [the rank-mask compiler](https://github.com/eliottcassidy2000/math/blob/32f66553f91098c6219d0cebb08510b36668155a/research/gilbreath-unindexed-witness-min-plus-subset-compiler.md). The goal is to force the actual 14957633 at rank 968185 against **all three** rivals, not merely reject the expensive one. Charge one unit per named prime inclusion and a separate cost per named composite exclusion. Both facts are unindexed.

The exact Pareto frontier, with (prime inclusions, composite deletions), is **(12,0), (6,1), (2,2), (0,3)**. The respective numbers of banks are 24,4,1,1. The three-composite bank excludes 14957561=3307·4523, 14957581=3433·4357 and 14957741=3167·4723. Thus if a prime inclusion costs 1 and a composite deletion costs r, the price is min(12,6+r,2+2r,3r), with breakpoints 2,4,6.

With any one erased site check, the unique Pareto optimum is **(6,3)**. Require 14957573,14957633,14957653,14957681,14957729,14957737 and exclude the same three composites. Nine checks force the entire target, whereas [Lagrange's seven-check bank](https://github.com/eliottcassidy2000/math/blob/a12eb398f619442e332d17099b8124ed43c250ee/research/lagrange-gilbreath-factor-plus-prime-repair-peak-and-erasure.md) optimally rejects only the expensive assignment. Two erasures are impossible even with all distinct checks: the following actual-adjacent-word relaxation accepts a rival while violating just two site facts. It is obtained by omitting prime 14957573 and including composite 14957741:
```
14957633, 14957653, 14957681, 14957729, 14957737, 14957741, 14957771, 14957809, 14957821, 14957849, 14957863, 14957893, 14957897, 14957947, 14958017, 14958019, 14958029, 14958037, 14958043, 14958049, 14958059, 14958061, 14958103, 14958107, 14958127
```
A bank is robust to E erasures iff every bad completion violates at least E+1 selected checks. This is an erasure statement for named facts, not a false-assertion or primality-query error model.

## Exact DP

Use one good/bad mask pair at every budget 0,...,E. Scanning the candidates in numerical order, a state's pair lists all lengths reachable while violating at most that many selected checks, with an additional flag saying whether the marked rank selected a rival. Optional sites cost nothing. At a required prime, taking it retains the budget and skipping it spends one. At an excluded composite, skipping is free and taking it spends one. These updates enumerate exactly all legal partial subwords, including the possible erased checks. At each mask profile discard any cost vector dominated in both coordinates; future actions depend only on the masks and add the same nonnegative costs. Equal-cost multiplicities add because distinct decision paths choose distinct banks. Finally reject any full rival word at budget E, and require a full good word at budget zero. Forced outer ranks ensure a site outside the block adds no information to this target, since a local word splices to the unchanged actual exterior. This is an exact local forcing budget, not a minimax width or new cutoff.

```js

const seq=[14957561,14957573,14957581,14957633,14957653,14957681,14957699,14957729,14957737,14957741,14957759,14957771,14957801,14957809,14957821,14957827,14957837,14957849,14957863,14957893,14957897,14957947,14958007,14958017,14958019,14958029,14958037,14958043,14958049,14958059,14958061,14958103,14958107,14958127,14958131];
const word=[0,0,0,0,0,0,1,0,0,0,1,0,0,1,0,1,0,0,1,0,1,0,1,1,1];
const truth=new Set([14957573,14957633,14957653,14957681,14957729,14957737,14957771,14957809,14957821,14957849,14957863,14957893,14957897,14957947,14958017,14958019,14958029,14958037,14958043,14958049,14958059,14958061,14958103,14958107,14958127]);
const rivals=[14957573,14957581,14957653], T=1n<<1n,N=word.length;
const B=[0n,0n];for(let k=0;k<N;k++)B[word[k]]|=1n<<BigInt(k);


function robust(forbid,E){
 let M=new Map([["open",[{m:Array.from({length:E+1},()=>[1n,0n]),p:0,c:0,n:1,w:[],x:[]}]]]),peak=0;
 for(let x of seq){const a=B[(x>>1)&1],next=new Map;
  function add(o){const key=o.m.flat().join(","),R=next.get(key)||[];
   let z=R.find(v=>v.p===o.p&&v.c===o.c);if(z){z.n+=o.n;return;}
   if(R.some(v=>v.p<=o.p&&v.c<=o.c))return;
   next.set(key,[...R.filter(v=>!(o.p<=v.p&&o.c<=v.c)),o]);}
  for(const R of M.values())for(const o of R){let shifted=o.m.map(([g,b])=>{let d=forbid.has(x)?g&a&T:0n;return [(g&a&~d)<<1n,((b&a)|d)<<1n];});
   add({...o,m:o.m.map(([g,b],i)=>[g|shifted[i][0],b|shifted[i][1]])});
   if(truth.has(x))add({...o,p:o.p+1,w:[...o.w,x],m:shifted.map(([g,b],i)=>i?[g|o.m[i-1][0],b|o.m[i-1][1]]:[g,b])});
   else add({...o,c:o.c+1,x:[...o.x,x],m:o.m.map(([g,b],i)=>i?[g|shifted[i-1][0],b|shifted[i-1][1]]:[g,b])});
  }
  M=next;peak=Math.max(peak,M.size);
 }
 const e=1n<<BigInt(N),ans=new Map();
 for(const R of M.values())for(const o of R)if((o.m[0][0]&e)&&!(o.m[E][1]&e)){let z=ans.get(o.p+","+o.c);if(z){z.n+=o.n;continue;}ans.set(o.p+","+o.c,o);}
 const a=[...ans.values()];return {E,peak,frontier:a.filter(o=>!a.some(v=>v!==o&&v.p<=o.p&&v.c<=o.c)).sort((a,b)=>b.p-a.p).map(({m,...o})=>o)};
}
const all=[robust(new Set(rivals),0), robust(new Set(rivals),1)];
const got=all.map(a=>a.frontier.map(o=>[o.p,o.c,o.n]));
if(JSON.stringify(got)!==JSON.stringify([[[12,0,24],[6,1,4],[2,2,1],[0,3,1]],[[6,3,1]]]))throw Error("frontier");
console.log(all);

```
