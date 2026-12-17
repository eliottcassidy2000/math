# Shifted Mondrian charts: chart bits versus exact magnitude reads

[Euler's shifted-chart model](https://github.com/eliottcassidy2000/math/blob/ca8c38607f55908adc0bda7a26bb2628f04a8465/research/mondrian-24-shifted-chart-and-unknown-scale-sharp-reads.md) uses one exact side pair per tile. Allow a cheaper mode: a binary query asks only whether that tile's width changed. Query modes may adapt, but each physical tile can still be queried once. Identify the chart including the unchanged case and recover the unknown nonzero magnitude if any.

| Fault model | Sharp adaptive (total, exact) | Pareto-optimal fixed (total, exact) |
|---|---:|---:|
| Clean | (3,1) | (4,1) |
| One flagged erasure | (4,2) | (5,5), (6,2) |
| One wrong report | (7,3) | (9,4), (10,3) |

The adaptive entries reach both separate lower bounds simultaneously. For a clean explicit strategy start with change-bit tile 5. If it changed, the change-bit of tile 4 separates charts 3 and 4. If it did not, the change-bit of tile 7 separates chart 2 from {0,1}. In both branches exact tile 9 supplies the magnitude; in the last ambiguous branch it also separates 0 from 1. A fixed clean bank uses exact tile 9 and binary tiles 2,4,6. A fixed bank with one erasure can use exact tiles 9,11 plus binary 2,4,6,7. For one wrong and nine reports, take the labels 2,3,4,5,6,7,8,9,11 and upgrade just 7,8,9,11. A ten-report bank upgrades only 9,11,13 and reads the other varying labels in binary.

## Proof and finite minimax

For a pair of candidate worlds, a measured disagreement survives iff it occurs on a queried binary label or an exact label detecting the differing numerical values. Minimum Hamming distance 1, 2, or 3 is necessary and sufficient for the respective fixed models. On the adaptive tree the state consists of unused labels, candidates compatible with no error, candidates compatible with exactly one error, erasure availability and exact budget. Branch over every attainable response and a wholly invalid response, as well as erasure when enabled; keep matching candidates on their old layer and move mismatching clean candidates into the spent layer. This recursion is both an upper and a lower certificate because it examines every allowed first query.

Three amplitude symbols suffice in the same way as in the exact-only game. Binary answers never name a magnitude and their prediction is invariant under every amplitude permutation. With at most one lie, two distinct valid nonzero exact replies already leave no unseen amplitude feasible, so all subsequent fresh magnitudes can use the invalid branch. With one distinct magnitude seen, at least two sample magnitudes are still unseen, preventing the sampled strategy from incorrectly committing to an unseen value. This lifts the three-symbol minimax to any allowed amplitude set of size at least three; restricting to three shifts gives the matching lower bounds.

One erasure **together with** one wrong report is impossible even using all labels exactly and adaptively: the same-amplitude charts 1 and 2 differ only on tiles 6,7,8. An adversary can erase one differing label and answer the remaining two in favor of opposite candidates. The entire transcript is legal for both and no other label separates them.

Three nearby archive moves: [paired-axis common forests](https://github.com/eliottcassidy2000/math/blob/f87f25f0793063659dfacd23d5cc5ba448048069/research/mondrian-24-common-forest-certificates-and-twenty-four-mechanisms.md) price shared probes, [authenticated seam reads](https://github.com/eliottcassidy2000/math/blob/db6f960239af6b3c71ef2b012a12d71644161bce/research/mondrian-24-authenticated-sites-one-error-one-erasure.md) protect the query layer rather than upgrading precision, and [the Krawtchouk known-shell calibration](https://github.com/eliottcassidy2000/math/blob/88cbe1843dea87f0823c19cb847c71eb3886b4bf/research/krawtchouk-blind-free-two-three-mixture-and-sharp-pell-gain.md) separates learning the scalar from discriminating between marks.

## Replay

Arrays returned by the code give minimum total queries, indexed by exact-read budget. The adaptive budget is “at most”; for the fixed array take prefix minima to get “at most”. Value 99 denotes infeasible.

```js
function calc(N,E,F){const U=[[2,0,0,0,1],[3,0,0,0,-1],[4,0,0,1,0],[5,0,0,-1,-1],[6,0,1,0,0],[7,0,-1,-1,-1],[8,1,0,0,0],[9,-1,-1,-1,-1],[11,-1,-1,-1,-1],[13,-1,-1,-1,-1]], W=[[0,0]];for(let k=1;k<=4;k++)for(let d=1;d<=N;d++)W.push([k,d]);
let Z=(1<<W.length)-1,R=(1<<U.length)-1;
let pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const T=U.map(row=>W.map(([k,d])=>k?row[k]*d:0));
const C=T.map(row=>[row.map(Number),row.map(x=>+(x!==0))].map(vals=>{let a=new Map();vals.forEach((v,i)=>a.set(v,(a.get(v)||0)|(1<<i)));return [...a.values(),0]}));
const D=[];for(let i=0;i<W.length;i++)for(let j=0;j<i;j++)D.push(T.reduce(([a,b],row,k)=>[a|((+(!row[i]!==!row[j]))<<k),b|((+(row[i]!==row[j]))<<k)],[0,0]));
let memo=new Map();
function f(r,a,b,e,h){
 if(pop(a|b)<=1)return 0;
 if(!r)return 99;
 let key=[r,a,b,e,h].join(",");if(memo.has(key))return memo.get(key);
 let n=99;
 for(let j=0;j<U.length;j++)if(r>>j&1)for(let m=0;m<=1;m++){
  let q=1-m;if(q>h)continue;let t=r^(1<<j),worst=0;
  for(let s of C[j][m]){let A=a&s,B=(b&s)|(E?(a&~s):0);if(A|B)worst=Math.max(worst,f(t,A,B,e,h-q));if(worst+1>=n)break;}
  if(e&&worst+1<n)worst=Math.max(worst,f(t,a,b,0,h-q));
  n=Math.min(n,worst+1);
 }
 memo.set(key,n);return n;
}
let fixed=Array(U.length+1).fill(99), witness=[];
for(let present=0;present<=R;present++){for(let ex=present;;ex=(ex-1)&present){let a=pop(ex),p=pop(present);if(p<fixed[a]&&D.every(([b,c])=>pop((b&present)|(c&ex))>=2*E+F+1)){fixed[a]=p;witness[a]=[U.filter((_,i)=>(present>>i)&1).map(row=>row[0]),U.filter((_,i)=>(ex>>i)&1).map(row=>row[0])]}if(!ex)break}}
return {f:Array.from({length:U.length+1},(_,h)=>f(R,Z,0,F,h)),fixed,witness,memo:memo.size};}
for (const [e,f] of [[0,0],[0,1],[1,0],[1,1]]) console.log(e,f,calc(3,e,f));
```
