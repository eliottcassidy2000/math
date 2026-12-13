# The five tilings remember a hidden Fibonacci state

The archive's [March tiling census](https://github.com/eliottcassidy2000/math/blob/ad6f04e0c9cd8b2c7d8d5844c79b4ae22b975c6e/05-knowledge/results/tiling_class_analysis_s204.out) and [July THM-1415 dictionary](https://github.com/eliottcassidy2000/math/commit/44a0644ad2a3211ada2e4a2f6a0baef1394ee3c9) count tilings with a specified path normalized to the same linear order. This note defines an end-overlap recursion on those tilings, then tracks exactly what breaks when one forgets the path. This is a new graph on the same underlying data, not a new definition of the arc-flip or complement metagraph.

## 1. The count 1,1,1,5

A tiling of order n is a tournament on the positions 0,…,n−1 with the consecutive arcs forced forward. A tiling over a fixed unrooted tournament T is a directed Hamilton path of T, modulo the action of Aut(T): label the positions by reading that path. Two choices give the same labelled board exactly when an automorphism carries one path to the other. An automorphism fixing a path fixes each position, so the action is free and the fiber is H(T)/|Aut(T)|.

At order four, the transitive class has one directed path and no symmetry. The directed triangle with an extra source or extra sink has three paths in either case, all identified by rotation. The remaining class has distinct roles even though its scores repeat: its two outdegree-one vertices are distinguished by their arc, as are its two outdegree-two vertices. Thus it is rigid. In the representative 0→1→2→3→0 with chords 0→2 and 1→3, it has the four cycle cuts plus 1302, the path using both chords. Those give the five distinct tilings. These explanations and arithmetic filtering of this particular fiber are also recorded in [the endpoint-selector calculation](https://github.com/eliottcassidy2000/abstract-structures/commit/2601fe27d862d236b40813fb52052ec03c67fc84).

## 2. Double line-digraph recursion and exact memory

Let G_n have the order-n tilings as vertices and the order-(n+1) tilings as directed arcs, from the length-n prefix to the length-n suffix. Keep the arcs individually labelled, so parallel arcs remain distinct. Then for n≥3,

    G_n = 2 L(G_(n−1)),

where L is the directed line graph and 2 means double each arc, not each vertex. Indeed two order-n tilings form a compatible ordered pair exactly when the last n−1 positions of the first agree with the first n−1 of the second. Every orientation of the larger interval is then specified except for the edge from its first to its last position. This gives the two lifts. Iterating shows the two sorts of forgotten information: overlap mismatches obstruct gluing; long edges not covered by any window remain free. This is separate from an unmarked vertex-deletion card or the older grid-reflection seam.

The random directed walk that chooses each outgoing labelled arc uniformly can be realized by successively appending a vertex with fresh independent fair arc bits, except for the forced edge to its predecessor. On order-n marked windows the exact mixing time to the uniform distribution is n−2 shifts (n≥3): after h shifts the initial suffix of length n−h is the only surviving initial payload. When it has length two its edge is forced; when it has length at least three, at least one initial chord is still visible. Single-time marked mixing does not imply finite memory after conditioning on observed unrooted classes.

**The order-four unrooted process is not Markov of any finite order.** Write the input bit L and output bit R for the left and right order-three tile; 0 means cyclic and 1 means transitive. The five tilings in the strong class S have the following multiplicities from L to R:

    M = [[2,1],[1,1]] = [[1,1],[1,0]]².

For the other three classes the ports are respectively 1→0 (source plus cycle), 0→1 (sink plus cycle), and 1→1 (transitive). To reproduce, encode the chords (02,03,13) as bits in this order, low bit first. The strong masks are 0,1,2,4,5. The other masks are 3,6,7 as displayed above. Given the previous R, the four choices of next tile with that L are equally likely; each has the same two end-to-end lifts.

Observe a source-plus-cycle or a sink-plus-cycle, and then k consecutive S's. The first observation sets the hidden bit to 0 or 1, respectively. Both histories with the same last k coarse symbols have positive probability. Their posterior rows are proportional to the two rows of M^k. They cannot coincide after normalizing because det(M^k)=1. The probability of a transitive next tile is one fourth the posterior probability of bit 1. The two predictions differ by the exact amount

    1 / [4 (e₀ M^k 1)(e₁ M^k 1)].

This proves the no-finite-memory claim, not merely failure of a one-step quotient. The difference decays like φ^(−4k), where φ=(1+√5)/2, but is never zero. Carrying the two posterior weights, or retaining the right triple for actually marked boards, is the precise repair.


**Exactly countably many predictive states.** Every non-S symbol sets the right bit deterministically, and each observation of S updates the posterior x=Pr(R=1) by x↦1/(3−x). The orbit from x=0 increases to (3−√5)/2 and the orbit from x=1 decreases to the same limit. Each orbit is strictly monotone, so their values are all distinct. The last non-S occurs almost surely in a stationary past, since each step has conditional probability of S at most 3/4. Thus the last non-S right bit and the time since that reset describe all positive-probability predictive states. No smaller identification is possible, since the chance of a transitive next tile is x/4. This sharp state description goes beyond the [concurrent short-edge Fibonacci transfer](https://github.com/eliottcassidy2000/abstract-structures/commit/2651c4605bc281fb492afb91742b665254ae92aa).

There is also an exact growth count. For k≥1, the number of order-(k+3) **fixed-path** tilings whose every consecutive four-vertex window has class S is

    2^binom(k,2) · F_(2k+3),    F₀=0, F₁=1.

In fact the forward compatibility lanes contribute 1ᵀM^k1=F_(2k+3), and the pairs separated by at least four positions, exactly binom(k,2) of them, are not seen by any window. Thus a polynomial-size port gives the recurrent part and the unobserved chords give the independent multiplier. This is a golden-ratio occurrence with a shared transfer matrix, not an analogy to the radical solvability of a quintic.

## 3. Arithmetic marks: two exact transfer rules and a sharp obstruction

**Square sums.** A named square-sum path can be glued across a shared ordered word by retaining its labels and rejecting repetitions. Its next step checks a+b is a square at the new seam. Forgetting labels is not safe, even if all unrooted classes agree. Along a path or a tree, choose alternating signs and replace a by ±a; then |signed(a)−signed(b)|=a+b on every selected edge. This extends to the *ambient* square-sum graph on [1,n] exactly when that graph is bipartite, because for positive distinct labels equal signs give |a−b|<a+b. The first obstruction is already n=15, on 1–3–6–10–15–1. For n≤14 the two color classes can be obtained by restriction from {1,2,4,6,9,11,13} and its complement in [1,14]. Thus the arithmetic sign conversion is sound on each spanning-tree chart but cannot always be made globally single-valued. If it is needed across all ambient edges, the bipartite double cover retains the missing sign globally. The [older exchange packet](https://github.com/eliottcassidy2000/math/blob/93d11d92b1f01fa0c9aa00a88497137cc262603c/05-knowledge/results/graceful_square_exchange_20261019.md) develops the distinct local square-sum insertion and fixed-endpoint exchange tests.

**Graceful trees.** For fixed labels 0,…,n−1, an existing graceful tree is a spanning tree with one edge of each length. Use it as a chart for labelled switching classes: make all its arcs point from smaller label to larger. Tree connectivity makes this switching normalization unique up to complementing all vertex-switch bits. Under a same-length tree exchange e→f, the outgoing edge e is uniquely determined by the length of f. The exchanged tree exists precisely when e lies on the old tree path connecting f's endpoints, the usual fundamental-cycle rule. Let C be either component of the old tree minus e. If the old chart's bit at f is zero (already forward), nothing changes in the literal orientation. If it is one, switch precisely the cut of C to normalize the new tree. In the new chart the non-tree bit at e equals the old bit at f, and every other common non-tree bit is changed exactly when it crosses this cut and the bit was one. After identifying the swapped coordinates this is a rank-at-most-one linear update over F₂, not a flip of only one distance coordinate. It preserves the switching class, not necessarily the original unrooted tournament. The proof supplies a chart transition conditional on having a graceful tree; it does not prove existence for every tree shape or connectivity of the graceful-tree exchange graph.

To join longer arithmetic words, a labelled path state stores the terminal label and the used-label set; the graceful version must also store used edge-length colors. Two internally graceful pieces with the same overlap can create a repeated color away from the overlap. The precise join test is disjointness of the off-overlap label and color sets, followed by any new seam test, rather than agreement of scalar fiber sizes. The graph-level transfer is exact; no unrestricted square-sum or Graceful Tree Conjecture claim follows.

## Replay

First certify the order-four fibers and port-weight matrix. Then compute the Fibonacci expression through 30 windows, check the square-sum obstruction and verify the doubled end-overlap counts through order six.

```js

const perms=a=>a.length?a.flatMap((v,i)=>perms(a.filter((_,j)=>i!==j)).map(q=>[v,...q])):[[]];
const pairs=n=>Array.from({length:n},(_,i)=>Array.from({length:n-i-2>0?n-i-2:0},(_,k)=>[i,i+k+2])).flat();
const arcs=(n,m)=>{let a=Array(n).fill(0);for(let i=0;i<n-1;i++)a[i]|=1<<(i+1);
 pairs(n).forEach(([i,j],k)=>{if(m>>k&1)a[i]|=1<<j;else a[j]|=1<<i});return a;};
const to=(A,i,j)=>(A[i]>>j)&1;
function can(A){
 let best=Infinity;for(const P of perms([...A.keys()])){let z=0;for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)z=2*z+to(A,P[i],P[j]);best=Math.min(best,z);}return best;
}
const bitBoard=(A,P)=>pairs(P.length).reduce((a,[i,j],k)=>a+(to(A,P[i],P[j])<<k),0);
const counts=new Map();const tiles=Array.from({length:8},(_,m)=>{const A=arcs(4,m),pp=perms([...A.keys()]);const H=pp.filter(P=>P.slice(1).every((j,i)=>to(A,P[i],j))).length;
 const aut=pp.filter(P=>A.every((_,i)=>A.every((_,j)=>to(A,i,j)===to(A,P[i],P[j])))).length;
 const c=can(A),R=bitBoard(A,[1,2,3]), L=bitBoard(A,[0,1,2]);counts.set(c,{A,H,aut,h:pp.filter(P=>P.slice(1).every((j,i)=>to(A,P[i],j)))});
 return {m,c,H,aut,L,R};
});
const rows=tiles.map(o=>tiles.map(v=>o.R===v.L?2:0));

const assert=(v,m)=>{if(!v)throw Error(m)};
const M=Array.from({length:2},()=>[0,0]);
for(const t of tiles)if(t.H===5)M[t.L][t.R]++;
assert(JSON.stringify(M)==="[[2,1],[1,1]]","heavy transfer");
const f=[0n,1n];for(let i=2;i<=70;i++)f.push(f[i-1]+f[i-2]);
let t=[1n,1n];
for(let k=0;k<=30;k++){
 assert(t[0]+t[1]===f[2*k+3],"Fibonacci count");
 t=[2n*t[0]+t[1],t[0]+t[1]];
}
const p=new Set([1,2,4,6,9,11,13]), sq=x=>Number.isInteger(Math.sqrt(x));
for(let i=1;i<=14;i++)for(let j=i+1;j<=14;j++)if(sq(i+j))assert(p.has(i)!==p.has(j),"square-sum bipartition");
const cy=[1,3,6,10,15];assert(cy.every((x,i)=>sq(x+cy[(i+1)%5])),"first odd cycle");
for(let n=4;n<=6;n++){
 const ext=new Map(),L=Array.from({length:2**pairs(n-2).length},()=>0);
 for(let m=0;m<2**pairs(n-1).length;m++){
  const A=arcs(n-1,m),p=[...A.keys()];
  L[bitBoard(A,p.slice(0,-1))]++;
 }
 for(let m=0;m<2**pairs(n).length;m++){
  const A=arcs(n,m),p=[...A.keys()];
  const u=bitBoard(A,p.slice(0,-1)),v=bitBoard(A,p.slice(1)),id=u+":"+v;
  ext.set(id,(ext.get(id)||0)+1);
 }
 assert([...ext.values()].every(w=>w===2),"two far-chord choices");
 assert(ext.size===L.reduce((z,b)=>z+b*b,0),"all compatible pairs");
}
console.log(tiles.map(t=>[t.m,t.H,t.aut,t.L,t.R]),M);

```

## 4. Even a hidden-state model cannot compress order five or six

The [rooted size-change card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-size-change/README.md) warns not to identify a fiber cardinality with a transport map, and the [rolling overlap card](https://github.com/eliottcassidy2000/abstract-structures/commit/d39719af2b98a3d2f838f1811e098c34ca327fe5) gives the two-state order-four transfer. A stronger hostile test is to let the proposed compressor use *any* stochastic hidden states, not just a coarser suffix mark. Orders five and six admit no such reduction at all below the full suffix cube.

For an order-n output window, use its incoming/outgoing order-(n−1) overlapping tilings as states (q=2^binom(n−2,2) states). Define T_c(i,j) to count n-tilings of class c whose prefix and suffix are i,j. Every row of sum_c T_c sums to b=2^(n−2), and every column does too; the stationary row is uniform. For any observed word w, its probability is

    q^(−1) b^(−|w|) · 1ᵀ T_w 1.

For word indices u,v, the unnormalized probability matrix 1ᵀT_u T_v1 factors through q states. A finite hidden-state model with s states would also factor the *probability* matrix through s; normalizing words only rescales rows and columns, so s is at least its rank. To prove rank q it suffices to show that the rows 1ᵀ T_u and columns T_v1 each span q dimensions. Exact elimination modulo 1009 suffices to certify full rank over the rationals. The finite results are:

| Output order | Suffix states q | Distinct one-step conditional histograms | Rank reached at lengths 0,1,… for both row and column spans mod 1009 |
|---:|---:|---:|---|
| 4 | 2 | 2 | 1,2 |
| 5 | 8 | 7 | 1,6,8 |
| 6 | 64 | 33 | 1,29,58,64 |

So even though a single next-step prediction identifies only 33 different order-five suffix marks at output order six, no model can reproduce the whole stationary observation process with fewer than 64 hidden states. This does not contradict countably many conditional predictive states at order four: someone who never sees the mark tracks a posterior over the hidden states, not a single one.

At output order five, the only one-step collision is between suffix masks 2 and 4 with (02,03,13) as low-to-high bits. The word of next unrooted classes (8,0), using the lexicographically minimum adjacency-word code in the replay, occurs in zero continuation addresses from 2 and one from 4 (out of 64 each). This is a concrete two-step hostile test, not just an abstract rank bound.

### State-rank replay

The code enqueues only new basis words; every dependent word has successors in the span of successors of the retained basis words. A full certificate is therefore finite without enumerating all class words of a given length.

```js

const perms=a=>a.length?a.flatMap((v,i)=>perms(a.filter((_,j)=>i!==j)).map(q=>[v,...q])):[[]];
const pairs=n=>Array.from({length:n},(_,i)=>Array.from({length:n-i-2>0?n-i-2:0},(_,k)=>[i,i+k+2])).flat();
const arcs=(n,m)=>{let a=Array(n).fill(0);for(let i=0;i<n-1;i++)a[i]|=1<<(i+1);
 pairs(n).forEach(([i,j],k)=>{if(m>>k&1)a[i]|=1<<j;else a[j]|=1<<i});return a;};
const to=(A,i,j)=>(A[i]>>j)&1;
function can(A){
 let best=Infinity;for(const P of perms([...A.keys()])){let z=0;for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)z=2*z+to(A,P[i],P[j]);best=Math.min(best,z);}return best;
}
const bitBoard=(A,P)=>pairs(P.length).reduce((a,[i,j],k)=>a+(to(A,P[i],P[j])<<k),0);


function depth(a,P=1009){
 const {q,all,n}=a;const cs=[...new Set(all.map(x=>x[2]))].sort((a,b)=>a-b);const F=cs.map(c=>all.filter(x=>x[2]===c));
 const mod=x=>(x%P+P)%P, inv=x=>{for(let i=1;i<P;i++)if(i*x%P===1)return i;};
 function run(trans){
  let B=[], piv=new Map(),front=[],stats=[];
  function add(v,w){
   let r=v.map(x=>mod(x));
   for(let i=0;i<q;i++)if(r[i]){if(piv.has(i)){let k=r[i],b=piv.get(i);for(let j=i;j<q;j++)r[j]=mod(r[j]-k*b[j]);}else{let k=inv(r[i]);r=r.map(x=>x*k%P);piv.set(i,r);B.push({v,w});return true;}}
   return false;
  }
  let v=Array(q).fill(1);add(v,[]);front=[{v,w:[]}];stats.push(1);
  while(front.length&&B.length<q){
   const out=[];for(const {v,w} of front)for(let j=0;j<F.length;j++){
    let u=Array(q).fill(0);
    for(let [l,r] of F[j])if(trans)u[r]+=v[l];else u[l]+=v[r];
    let nw=trans?[...w,cs[j]]:[cs[j],...w];if(add(u,nw))out.push({v:u,w:nw});
   }front=out;stats.push(B.length);
  }
  return {stats,B};
 }
 const obs=run(false),reach=run(true);
 const pair=obs.B.filter(x=>x.v[2]!==x.v[4]).slice(0,3);
 return {n,obs:obs.stats,reach:reach.stats,pair};
}


function observations(n){
 const q=2**pairs(n-1).length,t=2**pairs(n).length,all=[];
 const one=Array.from({length:q},()=>new Map());
 for(let m=0;m<t;m++){
  const A=arcs(n,m),v=[...A.keys()], l=bitBoard(A,v.slice(0,-1)), r=bitBoard(A,v.slice(1)), c=can(A);
  one[l].set(c,(one[l].get(c)||0)+1); all.push([l,r,c]);
 }
 const g=new Map();
 one.forEach((u,i)=>{const s=JSON.stringify([...u].sort(([a],[b])=>a-b));if(!g.has(s))g.set(s,[]);g.get(s).push(i);});
 return {n,q,all,signatures:[...g.values()]};
}
const o=[4,5,6].map(observations);
const d=o.map(x=>depth(x));
console.log(o.map(x=>[x.q,x.signatures.length]),d.map(x=>[x.obs,x.reach]));
if(JSON.stringify(o[1].signatures.filter(g=>g.length>1))!=="[[2,4]]")throw Error("tied pair");
for(let i=0;i<o.length;i++)if(d[i].obs.at(-1)!==o[i].q||d[i].reach.at(-1)!==o[i].q)throw Error("full rank");
const fam=o[1].all;
const cnt=i=>fam.filter(([l,r,c])=>l===i&&c===8).reduce((z,[l,r,c])=>z+fam.filter(([a,b,e])=>a===r&&e===0).length,0);
if(cnt(2)!==0||cnt(4)!==1)throw Error("two-word separation");

```
