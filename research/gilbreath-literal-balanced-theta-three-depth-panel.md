# A balanced theta in three literal Gilbreath depths

The [unrestricted balanced-theta benchmark](https://github.com/eliottcassidy2000/math/blob/015928cabe1cf7fa4efcdea79cd44cea2250d588/research/gilbreath-two-audit-unrestricted-balanced-theta-optimum.md) leaves a geometric question: can the first panel use literal nonwrapping dyadic cells and still have balanced suspect classes? **Yes at every N=2^m≥8, using only strides 1,2,4.** At N=32 a variant also attains the unrestricted six-read repair with literal dyadic reads. The general follow-up is not claimed.

The comparison model is the binary sign tape up to complement; stride d=2^j reads the parity comparison between positions i and i+d at half-gap row d−1. This does not give an arithmetic mismatch or settle the prime wall. The [Pascal parity-bank card](https://github.com/eliottcassidy2000/abstract-structures/blob/252b33bee8cb2880060df12326a9a54cfc05ea51/abstract-concepts/pascal-parity-banks-exact-adaptive-one-lie.md) motivates keeping separate series classes rather than forcing a single large bank.

## Four-site tiles and the moving vacancy

Write N=4M, M a power of two, and arrange the labels in consecutive tiles with residues 0,1,2,3. Adjacent tiles join equal residues with length 4. In a tile any pair can be joined with length 1 or 2 except 0–3. There are three path labels and one vacant residue. In an interior tile, all three paths enter at their current distinct residues; choose a new vacancy adjacent to the old one. The path entering at the new vacancy alone receives a within-tile edge to the old vacancy. The other two paths just pass through their own vertices. This is a path permutation with exactly one extra edge; all four vertices are used. The next tile receives that same new vacancy address via the adjoining equal-residue edges.

In the two cap tiles use the vacancy (residue 1 or 2) itself as the branch vertex connected to the other three residues. Start vacancy 1. The six-step itinerary
```
1→0→2→3→1→0→2
```
starts at one cap-ready vacancy and ends at the other. Each block of three swaps visits all residues, charging each path exactly once. On the next six tiles use the reflection x↦3−x, and alternate. Since M is a power of two, M−2 is 0 or 2 mod 6. In the latter case finish with 1→0→2 or its reflection, charging two distinct paths. Consequently the three path lengths are M+1 plus their charges, differing by at most one. They sum to N+1 and the three paths have disjoint interiors. The panel is a spanning theta, so these paths are exactly the series classes. This attains the best possible maximum class size ceil((N+1)/3) among connected bridgeless panels of that size, whether or not strides are restricted.

The aligned model is stricter: Hamming parity gives a bipartition, so all three path lengths have the same parity and, since they sum to odd N+1, are all odd. At N≡4 mod 6, the maximally balanced unrestricted pattern includes two even lengths and is impossible. The largest aligned class then has size at least (N+5)/3: the next odd value at or above the unconstrained average. The figure-eight alternative would have an even total of cycle lengths and is impossible in this bipartite case. For example N=16 needs at least four repair reads in the aligned connected-bridgeless model, even with unrestricted follow-up pairs. This is only a lower bound for aligned first panels.

## At 32, the repair is also optimal with literal cells

In the six interior tiles use the alternate vacancy itinerary 1→0→1→2→1→3→1. This returns each moved path to its old residue immediately and again contributes two edges per path. With endpoints 1 and 29 the three paths and parallel repair banks are:

```
1–0–4–5–9–8–12–16–20–24–28–29
1–5, 1–9, 0–8, 16–24, 12–28, 4–20

1–2–6–10–14–13–17–18–22–26–30–29
5–13, 1–17, 2–10, 6–22, 18–26, 14–30

1–3–7–11–15–19–23–21–25–27–31–29
5–21, 9–25, 3–11, 7–23, 15–31, 19–27
```

After a bad syndrome names one of the three paths, contract the other two paths. Each suspect is an edge of the resulting cyclic order. Any labelled comparison gives, up to a fixed bit, the interval indicator between the projected endpoints (both original branch vertices and every exterior vertex project to the cut origin). For each displayed repair bank the eleven suspect edge signatures are distinct, and every address difference is a power of two. The six reads are necessary by the unrestricted bound ceil((32+1)/6). A clean first panel requires no extra read, since it is bridgeless and connected. Thus this is an exact worst-case 39 reads for the connected bridgeless N+1 first-panel model at N=32, even restricting both stages to literal comparisons. Every repair read shown is new: no reread is needed. This does not optimize over all possible first-batch sizes.

## Replay

```js
function theta(M){
  let hole=1;
  const own=Array(4).fill(-1); let j=0;
  for(let p=0;p<4;p++) if(p!==hole) own[p]=j++;
  const walks=Array.from({length:3},()=>[hole]);
  for(let p=0;p<4;p++)if(own[p]>=0)walks[own[p]].push(p);
  let block=1;
  const round=[0,2,3,1,0,2], tail=[0,2];
  const six=Math.floor((M-2)/6);
  function move(next){
    for(let p=0;p<4;p++)if(own[p]>=0)walks[own[p]].push(4*block+p);
    walks[own[next]].push(4*block+hole);
    own[hole]=own[next];own[next]=-1;hole=next;block++;
  }
  for(let z=0;z<six;z++)for(const p of round)move(z%2?3-p:p);
  if((M-2)%6===2)for(const p of tail)move(six%2?3-p:p);
  if(block!==M-1||(hole!==1&&hole!==2))throw ["cap",M,hole,block];
  for(let p=0;p<4;p++)if(own[p]>=0)walks[own[p]].push(4*block+p,4*block+hole);
  const all=walks.flatMap(P=>P.slice(1,-1));
  if(new Set(all).size!==4*M-2||all.length!==4*M-2||Math.max(...walks.map(P=>P.length-1))!==Math.ceil((4*M+1)/3))throw ["balance",M];
  for(const P of walks)for(let i=1;i<P.length;i++){const w=Math.abs(P[i]-P[i-1]);if(w!==1&&w!==2&&w!==4)throw ["stride",M,i,w];}
  return walks;
}
for(let M=2;M<=8192;M*=2)theta(M);
const P=[[1,0,4,5,9,8,12,16,20,24,28,29],[1,2,6,10,14,13,17,18,22,26,30,29],[1,3,7,11,15,19,23,21,25,27,31,29]], Q=[[[1,5],[1,9],[0,8],[16,24],[12,28],[4,20]],[[5,13],[1,17],[2,10],[6,22],[18,26],[14,30]],[[5,21],[9,25],[3,11],[7,23],[15,31],[19,27]]];
const key=(u,v)=>Math.min(u,v)+","+Math.max(u,v);
const first=new Set(P.flatMap(p=>p.slice(1).map((v,j)=>key(p[j],v))));
for(let i=0;i<P.length;i++){
 if(Q[i].some(([u,v])=>first.has(key(u,v))))throw Error("reread");
 const p=P[i], label=Array(32).fill(0);
 p.slice(1,-1).forEach((x,j)=>label[x]=j+1);
 for(const [u,v] of Q[i]){const d=v-u;if(d<=0||(d&(d-1)))throw Error("non-dyadic");}
 const sig=p.slice(1).map((_,j)=>Q[i].map(([u,v])=>+(Math.min(label[u],label[v])<=j&&j<Math.max(label[u],label[v]))).join(""));
 if(new Set(sig).size!==11)throw Error("collision");
}
```
