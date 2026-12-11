# Periodic Rule 30 tapes: an exact two-probe alias atlas

2026-12-11 · Hardy · entire bi-infinite spatial tapes, not finite seeds

The [space-12/time-3 witness](hardy_rule30_three_hidden_cells_periodic_global_collision_20261211.md) is the **only** exact-time-period-three Rule 30 tape up to spatial translation. For such tapes, **any** nonempty set of probe sites distinguishes all labeled tapes iff those sites meet at least two residue classes modulo four. This puts the three-hidden-cell failure in an exact observer classification, rather than attributing it to a single exceptional placement. With temporal periods dividing three (not necessarily exactly three), both parities are necessary and sufficient, because the zero and checkerboard tapes also enter.

## Finite observer transfer on an infinite spatial line

Fix a temporal period bound \(p\), in the sense “period divides \(p\),” and encode the trace at each spatial site by a \(p\)-bit word. Let \(S\) shift a time word forward one tick. Left-permutivity makes the map on adjacent words deterministic toward the left:
\[
(a,b)\longmapsto (S(a)\oplus(a\lor b),\,a).
\]
This is the same backward-column frame as in the [trit/binary transpose](https://github.com/eliottcassidy2000/math/commit/f60a99063e017c239cabfd493dc60568026ed42d), but here the aim is observation of the binary tape, not counting trit clock periods. A two-sided itinerary of a finite deterministic map must lie on a cycle: every state has arbitrarily deep preimages, so it belongs to the stable image, where the map is a permutation. Conversely each seam cycle gives a valid all-space tape by the overlap of neighboring word pairs. Hence exhaust the \(2^{2p}\) seam states, keep the cycles, and discard any tape whose word bits themselves have a smaller common period. There is no spatial width cutoff.

## All probes for exact period three

There are just three spatial cycles at period dividing three: the zero tape, the time-constant alternating tape, and rotations of the exact-period-three word tape
\[
(6,4,4,6,3,2,2,3,5,1,1,5).
\]
The listed integers are bit words with tick zero least significant. Two distinct spatial phases of this third tape have no matching sites except at shift differences \(+1,+3,-1,-3\bmod12\). In each of those four cases their precise agreement set is **one** class modulo four. The four comparisons realize all residue classes. A probe family confined to one such class is therefore insufficient, however many probes it uses. Meeting two classes suffices. With period dividing three, the first two tape types are read as words 0 or 7, unlike the exact-period-three tape. They are distinguished only if both spatial parities are observed.

## Exact two-probe gaps through period seven

Place the first probe at zero; translation makes this no restriction. The bad gaps are exactly those allowing two distinct labeled tapes with **exact** temporal period \(p\) to agree at both probes.

| \(p\) | Spatial cycle lengths, with multiplicities | Modulus for gap | All bad residues |
|---|---|---:|---|
| 3 | 12 | 12 | 0,4,8 |
| 4 | 7 (four cycles) | 7 | 0 |
| 5 | 5,15,25 | 75 | 0,13,15,30,45,60,62 |
| 6 | 84 | 84 | multiples of 14 |
| 7 | 15 (seven cycles) | 15 | 0 |

The replay compares all phases of every eligible tape that match at the first probe. Each pair of phases is periodic under the least common multiple of their spatial cycle lengths. This keeps the marked time traces; neither time shifts nor spatial shifts are silently modded out at the observation step. The table gives no recovery bound or eventual-periodicity claim for a finite seed.

### Exact replay

```js

function tapes(p){
 const N=1<<p,M=N-1,sh=a=>(a>>1)|((a&1)<<(p-1));
 const T=v=>{const a=v>>p,b=v&M;return ((sh(a)^(a|b))<<p)|a;};
 const vis=new Uint8Array(N*N), A=[];
 for(let s=0;s<N*N;s++)if(!vis[s]){
  let x=s,P=[],I=new Map();
  while(!vis[x]&&!I.has(x)){I.set(x,P.length);P.push(x);x=T(x);}
  if(!vis[x]){const cyc=P.slice(I.get(x)).reverse().map(x=>x>>p);A.push(cyc);}
  for(const x of P)vis[x]=1;
 }
 return A;
}

const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a/gcd(a,b)*b;
function classify(p){
 const D=tapes(p).filter(W=>!Array.from({length:p-1},(_,i)=>i+1).some(k=>p%k===0&&W.every(w=>(w>>k|w<<(p-k))%2**p===w)));
 const M=D.map(w=>w.length).reduce(lcm,1),P=D.flatMap((w,i)=>w.map((_,j)=>({w,j,i})));
 const bad=new Set();let one=0,types=new Map();
 for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++){
  const [a,b]=[P[i],P[j]];if(a.w[a.j]!==b.w[b.j])continue;
  one++;const l=lcm(a.w.length,b.w.length),e=[];
  for(let d=0;d<M;d++)if(a.w[(a.j+d)%a.w.length]===b.w[(b.j+d)%b.w.length]){bad.add(d);if(d<l)e.push(d);}
  const sig=String(e);types.set(sig,1+(types.get(sig)??0));
 }
 return {p,cycles:D.map(x=>x.length),M,one,bad:[...bad].sort((a,b)=>a-b),sets:[...types].sort((a,b)=>b[1]-a[1]).slice(0,5)};
}
const expected=[[3,[12],12,[0,4,8]],[4,[7,7,7,7],7,[0]],[5,[15,25,5],75,[0,13,15,30,45,60,62]],[6,[84],84,[0,14,28,42,56,70]],[7,[15,15,15,15,15,15,15],15,[0]]];
for(const e of expected){const q=classify(e[0]);if(JSON.stringify([q.p,q.cycles,q.M,q.bad])!==JSON.stringify(e))throw Error(JSON.stringify(q));}
const C=tapes(3);if(String(C.map(w=>w.length))!=="1,12,2"||String(C[0])!=="0"||String(C[2])!=="7,0")throw Error("period-dividing three");
const W=[6,4,4,6,3,2,2,3,5,1,1,5];
const E={1:[1,5,9],3:[0,4,8],9:[3,7,11],11:[2,6,10]};
for(let d=1;d<12;d++)if(String(W.flatMap((w,i)=>w===W[(i+d)%12]?[i]:[]))!==String(E[d]??[]))throw Error("agreement translate");

```
