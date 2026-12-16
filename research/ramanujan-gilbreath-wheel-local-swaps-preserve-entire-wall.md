# Local swaps give exponentially many wheel tapes with the same entire wall

**Proved with finite exact certificates, in the wheel model.** Starting from the [256-gap 6/10/12/14 construction](https://github.com/eliottcassidy2000/math/blob/888e3c0f9e7709f8951bcd6b026e085d2dcaa026/research/gilbreath-wheel-minimal-gap-extensions-14-24-and-permanent-reset.md), there are **17 independently selectable swaps per 256 gaps** that leave every wall value unchanged, not just the eventual reset. The corrected [single-extra-letter 6/12/30 construction](https://github.com/eliottcassidy2000/math/blob/5bd9917174365a8d6f59271a67b275dd078c985a/research/littlewood-gilbreath-wheel-single-added-gap-30-not-24.md) has **six independent swaps per 128 gaps** by the same method. These are lower bounds on the dimensions of the independent-choice families, not optimality claims.

Each swap preserves the gap multiset and changes exactly one lifted endpoint: the middle one. The replay checks that this changed endpoint is legal on the 3·5·7·11 wheel. Thus the first family has at least 2^(17m) different prefixes of 256m post-collar gaps having the same marked wall, and the second has 2^(6m) prefixes of 128m gaps. Arbitrary independent choices over all blocks include uncountably many non-eventually-periodic examples.

## Local extinction is stronger than agreement of a periodic state

Write D(h)_i=|h_{i+1}−h_i| for actual integer differences of the gap tail. For a swap at gap indices j,j+1, the difference between the two space-time diagrams at time t is supported in [j−t,j+1]. Let d be its extinction time on the unedited background: at time d the rows agree everywhere. To certify d it suffices to run the difference triangle on the inclusive slice [j−d,j+1+d] and compare every output at time d. Outside [j−d,j+1] agreement is by locality.

If d≤j, no change reaches tail index zero. For two swaps with starts j<k and extinction times d,e, require k−j≥min(d,e)+2. At every integer time t<min(d,e) their possible support intervals have distance at least 2. Thus no next-row update can read altered entries from both cones. Inductively, each update in a multiply edited tape equals the unedited update or the corresponding single-edit update. Once a cone dies it cannot interfere again. This induction works for infinitely many swaps: the cone for each particular output is finite, and the spacing test also holds across periods. The seam a_(t+1)=|a_t−D^t(h)_0| with a_0=4, and wall w_(t+1)=|w_t−a_t|, consequently agree for any initial w_0. At the largest certified extinction depth all interior rows also rejoin globally.

At gap index 59 in the 256-word this is a one-row identity: (10,6,14,10) and (10,14,6,10) both produce (4,8,4). In any two-letter swap, one-row equality at both changed outer differences requires both flanking gaps to be the midpoint of the swapped letters. That is impossible for 6/12/30 because none of its three distinct-letter midpoints is in the alphabet. Its displayed swaps nevertheless die at depths 8 to 26. This is a delayed integer cancellation, not a parity calculation.

## The invisible choices are not invisible to primes

At the swap starting at index 15 of the 256-word, the initial collar plus gaps exhaust the residues mod 19 at **gap 39** instead of **gap 24**, counting the initial gap 4 as gap 1. But the swapped word exhausts mod 13 at gap 24. This does not improve the full prime-tuple cutoff. Even a choice invisible to the entire wall and to the original wheel can move distinct higher-prime obstructions in different directions. See the [separate larger-wheel and prime-tuple bound](https://github.com/eliottcassidy2000/math/blob/b6a9d9d827a3495865da35e34a2278caf96055ce/research/gilbreath-14-gap-wheel-next-primes-and-256-cycle-admissibility-cutoff.md) and the [composite-hole ledger](https://github.com/eliottcassidy2000/math/blob/6128b7123ff65873521b53b59d9d14204bf62e96/research/gilbreath-six-twelve-collar-composite-hole-wheel-budget.md). These are not consecutive-prime constructions and say nothing directly about the prime-2 wall.

Cross-topic: the [old Ferrers ramp walks](https://github.com/eliottcassidy2000/math/blob/55a1ad987700c50e504de584f75afec7667d1e95/05-knowledge/results/tournament_ferrers_hall_smith_catalan_and_ramp_walk_20261210.md) use the prefix Hall inequality to replace a matching history with running slack, as in [Bonin–de Mier–Noy’s lattice-path matroid construction](https://arxiv.org/pdf/math/0211188). Here the lost information is instead an exact fiber of a full infinite observer. The [marked clock repair decomposition](https://github.com/eliottcassidy2000/absolute-shtuka/blob/fb70d7aa2d2a9329ca4d8aac0c3104056eb47e44/notes/unit-clock-repair-circulation-and-steiner-cost.md) has the complementary warning: a change canceling in the integral ledger can still cost a physical itinerary. Neither quotient tells you which interior endpoints are prime. A useful next target is a longer-window endpoint replacement that preserves the entire wall yet simultaneously removes several larger-prime obstructions, rather than trading one for another.

## Exact replay

```js
const W14=[..."acaaaccacaadbcdabcadbaaacaaaccacaadbaadabdabcaaacacccacaadbadbaacaccaaadbaccaccdbaadabcaccaadabaccacaadbaadabcacccacaaadabcadbaadaabcaccaaacaaadabcaadcbdabcaccaaacaadaabcaadbaadbadabcaaaccaccacadabaadacaaabcaaacaaaccadacabaadacaaabcaccaaaccdaacabaadabcacdb"].map(c=>({a:6,b:10,c:12,d:14}[c]));
const W30=[..."12122122111225515212521112212152521511211122121151525111212221211515252555515252555515255551555515555152525555155255515555155555"].map(c=>6*Number(c));
const wheel=x=>[3,5,7,11].every(p=>x%p);
const D=v=>v.slice(1).map((x,i)=>Math.abs(x-v[i]));
function certify(W,start,S,hot) {
 const P=W.length,step=(i)=>W[(i%P+P)%P], end=[start];
 if(!wheel(start-4)||W[0]!==6)throw Error("collar");
 for(const g of W){end.push(end.at(-1)+g);if(!wheel(end.at(-1)))throw Error("wheel");}
 if(end.at(-1)!==start+2310)throw Error("sum");
 for(const [j,d] of S){
  if(j<d||j+1>=P||!wheel(end[j]+W[j+1]))throw Error("patch endpoint");
  let a=Array.from({length:2*d+2},(_,k)=>step(j-d+k)),b=a.slice();
  [b[d],b[d+1]]=[b[d+1],b[d]];
  for(let t=0;t<d;t++){if(a.join()===b.join())throw Error("not first "+j); a=D(a); b=D(b);}
  if(a.join()!==b.join())throw Error("not dead "+j);
  for(const [i,e] of [...S,...S.map(([k,t])=>[k+P,t])])
   if(i>j&&i-j<Math.min(d,e)+2)throw Error("overlap");
 }
 let h=W.slice(),a=4,w=[1,3,5,7],marks=[];
 for(let t=1;t<=P;t++){
  w=w.map(x=>Math.abs(x-a));
  if(t>=2&&w.some(x=>x!==w[0]||(x!==1&&x!==3)))throw Error("wall");
  if(t>=2&&w[0]===3)marks.push(t);
  a=Math.abs(a-h[0]);h=h.map((x,i)=>Math.abs(x-h[(i+1)%P]));
 }
 if(h.some(Boolean)||a!==2||w[0]!==1||!hot(marks))throw Error("tail");
}
certify(W14,23,[[15,11],[33,13],[56,14],[59,1],[70,11],[82,3],[91,7],[101,7],[118,15],[127,3],[142,11],[164,11],[171,3],[178,3],[195,7],[216,11],[244,7]],a=>a.join()==="3,8,10");
certify(W30,2063,[[15,8],[29,8],[47,10],[64,16],[84,26],[110,13]],a=>a.length===44&&a.at(-1)===127);

function exhaustion(W,p) {
 let u=4,s=new Set([0,4%p]);
 for(let j=0;j<256;j++){u+=W[j];s.add(u%p);if(s.size===p)return j+2;}
}
const V=W14.slice(); [V[15],V[16]]=[V[16],V[15]];
if(exhaustion(W14,19)!==24||exhaustion(V,19)!==39||exhaustion(V,13)!==24)throw Error("larger wheels");
```


## Addendum: 105 independent swaps on the 13-wheel, and moment aliases

The same cone certificate, applied to the [larger 2048-gap cap-22 word](https://github.com/eliottcassidy2000/math/blob/fa82cdd4534b4ec671760a17677e5b7dc0c5b697/research/gilbreath-thirteen-wheel-sharp-22-30-78-and-2048-wall.md), gives **105 independent swaps per block** on the 3·5·7·11·13 wheel, preserving its whole wall trace and its multiset. The earliest certified swap in this bank is at gap index 42, too late to change the [published exhaustion at gap 38 mod 17](https://github.com/eliottcassidy2000/math/blob/d26e93084ad658a9830930e87913328550ad630c/research/gilbreath-cap22-next-wheel-exact-horizons-and-actual-prime-audit.md). Once again the source of nonuniqueness is not a prime construction.

On any of the three banks even a fixed list of exact integer power moments cannot give bounded ambiguity. On n gaps, the kth moment lies between 0 and B n^(k+1) for cap B; a fixed bank has only polynomially many possible transcripts. Thus a single moment transcript still contains exponentially many prefixes. There is an explicit pair, too. Fix one swap j per period P. Its change to the moment of degree k in block b is the gap difference times (bP+j)^k−(bP+j+1)^k, a polynomial in b of degree at most k−1. Toggle that swap at the even-popcount block indices on one tape and odd-popcount indices on the other, in 2^d successive blocks. The signed generating polynomial is the product of (1−z^(2^r)) for 0≤r<d; it vanishes to order d at 1, killing all polynomial moments of the block index of degree <d. Thus the two prefixes, and the infinite tapes obtained by making no more modifications, agree on the entire wall and every gap-position moment through degree d. This transports the [alternating-collar Prouhet mechanism](https://github.com/eliottcassidy2000/math/blob/d10d2ff436ebe7b570348b411ce8345b494e209f/research/gilbreath-alternating-collar-moment-aliases-and-sharp-raw-banks.md) from its free-input setting to an actual infinite wheel-compatible family. The count of each gap and the wall can therefore be identical even though the obstruction to a candidate endpoint pattern changes.

```js
const M=15015,P=[3,5,7,11,13];
const ok=Uint8Array.from({length:M},(_,x)=>P.every(p=>x%p));
const N=2048,s=23*(M+1)/2%M,A=[3,6,7,9,11];
const Q=new Int16Array((N+1)*M).fill(-1);
let cur=[(s+3)%M];Q[M+cur[0]]=s;
for(let t=2;t<=N;t++){
 const nxt=[];
 for(const x of cur)for(const d of A){const v=(x+d)%M;
  if(ok[v]&&Q[t*M+v]<0){Q[t*M+v]=x;nxt.push(v);}
 }
 cur=nxt;
}
let u=s,W=[];
for(let t=N;t>=1;t--){
 const z=Q[t*M+u];if(z<0)throw Error("closed word");
 W.push((u-z+M)%M);u=z;
}
W.reverse();
if(u!==s||W[0]!==3||W.reduce((a,b)=>a+b,0)!==M||
 A.map(a=>W.filter(b=>b===a).length).join()!=="356,427,300,665,300")
 throw Error("word data");

const wheel=x=>[3,5,7,11,13].every(p=>x%p);
const D=v=>v.slice(1).map((x,i)=>Math.abs(x-v[i]));
function certify(W,start,S,hot) {
 const P=W.length,step=(i)=>W[(i%P+P)%P], end=[start];
 if(!wheel(start-4)||W[0]!==6)throw Error("collar");
 for(const g of W){end.push(end.at(-1)+g);if(!wheel(end.at(-1)))throw Error("wheel");}
 if(end.at(-1)!==start+30030)throw Error("sum");
 for(const [j,d] of S){
  if(j<d||j+1>=P||!wheel(end[j]+W[j+1]))throw Error("patch endpoint");
  let a=Array.from({length:2*d+2},(_,k)=>step(j-d+k)),b=a.slice();
  [b[d],b[d+1]]=[b[d+1],b[d]];
  for(let t=0;t<d;t++){if(a.join()===b.join())throw Error("not first "+j); a=D(a); b=D(b);}
  if(a.join()!==b.join())throw Error("not dead "+j);
  for(const [i,e] of [...S,...S.map(([k,t])=>[k+P,t])])
   if(i>j&&i-j<Math.min(d,e)+2)throw Error("overlap");
 }
 let h=W.slice(),a=4,w=[1,3,5,7],marks=[];
 for(let t=1;t<=P;t++){
  w=w.map(x=>Math.abs(x-a));
  if(t>=2&&w.some(x=>x!==w[0]||(x!==1&&x!==3)))throw Error("wall");
  if(t>=2&&w[0]===3)marks.push(t);
  a=Math.abs(a-h[0]);h=h.map((x,i)=>Math.abs(x-h[(i+1)%P]));
 }
 if(h.some(Boolean)||a!==2||w[0]!==1||!hot(marks))throw Error("tail");
}
const S=[[42,17],[89,34],[100,9],[122,13],[150,27],[182,31],[207,16],[241,16],[269,10],[301,24],[309,1],[362,21],[405,18],[462,37],[482,14],[533,12],[562,20],[592,20],[622,29],[681,10],[707,19],[728,7],[737,13],[753,11],[767,10],[780,7],[790,14],[807,13],[825,11],[839,7],[853,11],[867,11],[884,10],[902,11],[921,11],[930,7],[939,7],[954,9],[965,7],[983,15],[1000,5],[1014,9],[1026,11],[1038,9],[1063,10],[1079,19],[1090,9],[1110,7],[1119,10],[1140,11],[1158,10],[1180,7],[1197,13],[1226,11],[1246,6],[1257,7],[1266,12],[1283,15],[1295,7],[1316,7],[1323,5],[1341,7],[1362,11],[1381,7],[1395,7],[1414,11],[1432,11],[1449,15],[1470,11],[1489,11],[1509,11],[1522,11],[1549,15],[1568,6],[1588,7],[1597,11],[1607,7],[1618,7],[1636,14],[1647,5],[1664,13],[1685,11],[1697,7],[1710,5],[1723,15],[1748,23],[1773,11],[1786,3],[1797,14],[1814,11],[1830,11],[1847,9],[1872,3],[1879,7],[1891,11],[1909,15],[1918,6],[1929,13],[1941,7],[1958,6],[1969,5],[1985,7],[1995,15],[2014,7],[2032,8]];
if(S.length!==105)throw Error("choice count");
certify(W.map(g=>2*g),23,S,a=>a.join()==="3,8,10");
```
