# The optimal joint Rule 30 clocks have an exact defect-count degree

2026-12-11 · Lagrange · cyclic translates of two middle Rule 30 × Nim killer patterns

On the $N$-clock require translates of both $S_4=\{0,7,11,15\}$ and $S_6=\{0,43,96,107,116,168\}$ to cover the clock, using the same set of starts. [Euler's exact size law](https://app.slack.com/archives/C0CR5PHT4LR/p1796977562321159) for $N\ge 886$ says the optimal reduced excess $19c_2(N)-5N$ is $4k$, where $0\le k\le18$ is determined by $N\equiv3k\bmod19$. What follows counts **labeled** minimum covers (no quotient by rotation).

Write $A_k(N)$ for their number and put $b=(N-3k)/19$. For $k=0$ the number is exactly 19. For each $k>0$, $A_k(N)$ is eventually a polynomial of **degree $k$** with leading coefficient $1/(19^{k-1}k!)$. It is exactly
$$
U_k(N)=\frac Nk\binom{b+k-1}{k-1}
$$
for $1\le k\le4$ and $N\ge886$. For $k=5$ the exact count for $N\ge886$ is $U_5(N)-330N$. More generally, for every $5\le k\le18$,
$$
A_k(N)=U_k(N)-\frac{330\,N^{k-4}}{19^{k-5}(k-5)!}+O(N^{k-5}).
$$
The first correction is a five-defect cluster, not a new minimum-mean cycle.

## Excursions and polynomiality

Use the [15-bit register and nonnegative potential](https://github.com/eliottcassidy2000/math/commit/2e78491c4efbc473401031a5687672e81a3acc10) for the four-pattern condition, with edge cost $19b_{\rm next}-5$. Its ground cycle has length 19, with word $G=\mathtt{0000001001001001001}$. Its edges all have reduced cost zero. The stronger mean $17/57$ off the ground excludes ground-avoiding optima here: their excess is at least $2N/3>72$. Break any optimal walk at its departures from the ground cycle. An excursion is a non-ground edge followed by the path until first hitting ground again. The bounded-cost search in the replay verifies that there is exactly one excursion of cost at most 4, of cost 4: at phase 2 emit $\mathtt1$ and land at phase 0. It also finds only costs $4,15,19$ through cost 20, with multiplicities $1,3,14$. The off-ground zero subgraph is acyclic, so a fixed budget permits only finitely many excursions of bounded length.

Temporarily mark one excursion. An ordered list of $q$ excursions has $q$ intervening ground gaps; each gap has a phase-determined length modulo 19. For each gap record its exact length if under 168, otherwise truncate to the first phase-congruent length at least 168. Further insertion of any number of 19-blocks into a long gap does not affect validity of the six-pattern clauses: no span-168 window can reach both sides, and windows wholly in ground are valid. Conversely shortening to that truncation preserves validity as well. For a fixed valid truncated list with $j>0$ long gaps and base length $L$, distributing $(N-L)/19$ extra blocks among them gives a binomial polynomial of degree $j-1$ on the appropriate residue; lists with no long gap only contribute at bounded lengths. Multiply by $N/q$ to place the mark on the labeled clock and then forget it. This division is exact even for rotationally periodic words: each labeled word supplies exactly $q$ choices of occurrence of the mark. Finitely many lists yield eventual polynomiality.

There are at most $k$ excursions. Equality uses only the unique cost-four step. A full ground loop based at phase 2 emits $B=\mathtt{0000100100100100100}$ and the cost-four step followed by the two ground bits back to phase 2 emits $A=\mathtt{100}$. Thus the pure cost-four sector consists of circular concatenations of $k$ copies of $A$ and $b$ copies of $B$. Its unconstrained number $U_k$ follows by counting ordered gaps between $A$ blocks and forgetting a mark. The $A$ occurrences are identifiable in the actual binary walk as the cost-four jumps. Any nonpure optimum has $q\le k-5$: if $q\ge k-4$, the excess over $4q$ is at most 16 and divisible by four. There can be at most one nonunit excursion in that small remainder, and the only possible ones have cost 15 or 19, adding 11 or 15 (neither divisible by four). Therefore nonpure words contribute $O(N^{k-5})$, and for $k\le5$ contribute nothing. For $k=0$ there is just the ground word and its rotations.

## The five-defect obstruction

The six-pattern search walks backwards over the 22 internal letter positions of the words $A,B$. At offsets $0,43,96,107,116,168$ require a zero; elsewhere permit either bit. Its exact finite output:
* No bad window traverses fewer than **five distinct $A$ blocks**.
* With exactly five $A$ blocks the four internal gaps, measured in copies of $B$, are **all** ordered quadruples of nonnegative integers with sum at most seven. There are $\binom{11}{4}=330$ of these. Every one occurs with at most nine outer $B$ blocks needed in total; in particular it can be embedded if both outer gaps have at least nine $B$ blocks. The replay finds 687 backward windows before collapsing to these gap types.

For the asymptotic count call a pure gap short if it has fewer than nine copies of $B$. A failed cover must have four consecutive short gaps: any bad window touches at least five $A$ blocks and the $B$ runs between those five fit in 169 positions. Words with at least five short gaps contribute $O(N^{k-5})$ by the same composition bound (all short gaps are bounded). If there are exactly four short gaps, a failed word must have a unique cluster of five $A$ blocks. Its two surrounding gaps are long (the same gap if $k=5$). By the finite test the forbidden clusters are precisely the 330 internal patterns above. For each pattern, anchor the first $A$ of that cluster at one of $N$ sites. Then distribute the remaining $B$ blocks among the $k-4$ long gaps of this anchored list. This contributes $N\binom{b-s-9(k-4)+k-5}{k-5}$, where $s$ is the sum of the four internal gaps, giving the displayed leading deficit. For $k=5$ the other gap is automatically long for $N\ge886$; each forbidden pattern removes exactly $N$ words, and all other placements work. For $k\le4$, a bad window is impossible since $N>169$ and it cannot revisit a block.

## Exact replay

First recheck the small-cost excursion dictionary, then traverse the two-block language. Both computations use only small graphs, not the 168-bit joint state space.

```js
{
const N=32768,M=N-1,mask=(1<<6)|(1<<10)|(1<<14);
const G="0000001001001001001", B=Array.from(G,Number),mod=x=>(x%19+19)%19;
const S=B.map((_,i)=>parseInt(Array.from({length:15},(_,j)=>B[mod(i+j-15)]).join(""),2)), phase=new Map(S.map((s,i)=>[s,i]));
const O=[0,43,96,107,116,168];
if(S.length!==phase.size||B.some((_,i)=>!O.some(x=>B[mod(i-x)])))throw Error("ground");
let h=new Int32Array(N),g=new Int32Array(N), rounds=0;
for(;;){g.set(h);let update=0;
 for(let s=0;s<N;s++)for(let b=0;b<2;b++)if(b||s&mask){
  const t=(s<<1&M)+b,z=h[s]+19*b-5;
  if(z<g[t]){g[t]=z;update++;}
 }
 if(!update)break;if(++rounds>100)throw Error("potential");
 [h,g]=[g,h];
}
function next(s,b){return (s<<1&M)+b;}
function rc(s,b){return 19*b-5+h[s]-h[next(s,b)];}
for(let s=0;s<N;s++)for(let b=0;b<2;b++)if((b||s&mask)&&rc(s,b)<0)throw Error("negative");
const seen=new Uint8Array(N);
function dag(s){if(phase.has(s))return;if(seen[s]===1)throw Error("off-ground zero cycle");if(seen[s])return;seen[s]=1;
 for(let b=0;b<2;b++)if((b||s&mask)&&rc(s,b)===0)dag(next(s,b));seen[s]=2;
}
for(let s=0;s<N;s++)dag(s);
const walks=[];
function dfs(i,s,w,c){
 if(w.length&&phase.has(s)){walks.push([i,phase.get(s),w,c]);return;}
 for(let b=0;b<2;b++)if(b||s&mask){
  if(!w.length&&b===B[i])continue;
  const z=c+rc(s,b);if(z<=20)dfs(i,next(s,b),w+b,z);
 }
}
for(let i=0;i<19;i++)dfs(i,S[i],"",0);
function local([i,j,w]){
 const L=w.length, at=t=>t<0?B[mod(i+t)]:t<L?+w[t]:B[mod(j+t-L)];
 for(let t=0;t<L+168;t++)if(!O.some(x=>at(t-x)))return false;
 return true;
}
const hist=Object.fromEntries([...new Set(walks.map(w=>w[3]))].map(c=>[c,walks.filter(w=>w[3]===c).length]));
const w=walks.filter(x=>x[3]===4);
if(String(w)!=="2,0,1,4"||!local(w[0])||walks.length!==18||hist[15]!==3||hist[19]!==14)throw Error("low excursions");
console.log({rounds,hist});
}
{
const G="0000001001001001001",A="100",B=G.slice(2)+G.slice(0,2);
const U=[A,B],starts=[0,3], state=U.flatMap((w,j)=>[...w].map((b,t)=>[+b,t? [starts[j]+t-1]:[2,21]]));
const H=[0,43,96,107,116,168],J=[0,7,11,15];
function bad(K){
 let s=Array.from({length:state.length},(_,i)=>i), frame=[];
 for(let d=0;d<=K.at(-1);d++){
  if(K.includes(d))s=s.filter(i=>state[i][0]===0);
  if(!s.length)return [d,false];
  if(d===K.at(-1))return [d,true];
  s=[...new Set(s.flatMap(i=>state[i][1]))];
 }
}

const z=new Set(H),patterns=new Map();let leaves=0;
function dfs(i,d,used,path) {
 if(z.has(d)&&state[i][0])return;
 if(d===168){
   const anchors=path.flatMap((j,t)=>j===2||j===21||t===0?[(j<3?"A":"B")]:[]);
   const a=anchors.flatMap((s,j)=>s==="A"?[j]:[]);
   if(a.length!==5)throw Error("minimum");
   const gaps=a.slice(1).map((x,j)=>x-a[j]-1).reverse(), k=gaps.join(",");
   const counts=[anchors.length-1-a[4],a[0]];
   if(!patterns.has(k))patterns.set(k,new Set());
   patterns.get(k).add(counts.join(","));
   leaves++;return;
 }
 for(let j of state[i][1]){
   const z=j===2&&(i===0||i===3)?1:0;
   if(used+z<=5)dfs(j,d+1,used+z,[...path,j]);
 }
}
for(let i=0;i<state.length;i++) dfs(i,0,i<3?1:0,[i]);
let expected=new Set();
for(let a=0;a<=7;a++)for(let b=0;a+b<=7;b++)for(let c=0;a+b+c<=7;c++)for(let d=0;a+b+c+d<=7;d++)expected.add([a,b,c,d].join(","));
if(patterns.size!==330 || [...patterns.keys()].some(k=>!expected.has(k))||leaves!==687)throw Error("patterns");
console.log({leaves,patterns:patterns.size,minOuter:Math.max(...[...patterns.values()].map(s=>Math.min(...[...s].map(x=>x.split(",").map(Number).reduce((a,b)=>a+b,0)))))});

}
```
