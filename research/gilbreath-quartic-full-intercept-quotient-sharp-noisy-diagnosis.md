# Diagnose the full quartic intercept transcript, not just legality

The [eight-intercept test](https://github.com/eliottcassidy2000/math/blob/86a2304ce85261fb83d4eaefa179ea7ddacd3d8e/research/gilbreath-quartic-alias-conflicts-eight-intercept-certificate.md) distinguishes legal and illegal markings. The [ten-mark obstruction](https://github.com/eliottcassidy2000/math/blob/1734403975cc49620a4797e66516397b21fb149d/research/gilbreath-quartic-alias-local-ten-mark-interaction.md) shows that one local checkpoint query is not just a list of pairwise conflicts. Here is the full observable quotient and the sharp fixed noisy budget for reconstructing that quotient.

## Six states per opposite pair

For each opposite-request pair, write a four-bit mask as (left owner duplicate, right owner duplicate, left request, right request), in increasing bit order. In decimal, the six classes are
```
{0,1,2,3,4,6,8,9}, {5}, {7}, {10}, {11}, {12,13,14,15}.
```
Use representatives 0,5,7,10,11,12. On all four opposite pairs these classes give exactly 6^4=**1,296** distinct complete pass/fail transcripts among the 65,536 input markings. Every phase factors through the four local states, but not as an OR of its isolated local restrictions: 154 distinct phase types are jointly sensitive while passing all isolated local states. Consequently the globally observable object is neither the full list of marks nor just the pairwise conflict list. One can decode it with 12 physical intercepts, e.g. triples (64,94,154), (62,92,152), (58,88,148), (56,86,146) in the four opposite pairs. More generally, count only differently named intercepts modulo 2145.

## Exact fixed noisy diagnosis

For t wrong answers and e flagged erasures put d=2t+e+1. The optimum number of fixed distinct phases is
```
4 max(3d, 4d−11),    1 ≤ d ≤ 15.
```
For d>15 even the full bank fails. Compare the same fault model for [deciding legality](https://github.com/eliottcassidy2000/math/blob/a72c6fca034e4eb3179ae7aa9ebbbe43e66e3212/research/gilbreath-quartic-alias-fixed-adaptive-noisy-intercept-budgets.md), which needs 8d fixed phases. One wrong report therefore needs 36 fixed reads for diagnosis rather than 24 for legality. At d=15, diagnosis needs 196 reads.

The census has two key facts. A phase with nontrivial isolated readings acts on exactly one pair, and conversely every such phase is a **pure** test depending only on that pair's state for all markings. The eight pure signatures, in the order of six representatives above, have multiplicities
```
111110  110100  100110  111000  110110  111100  100100  110000
   88       7      13      13       9       9       2       2
```
in each block. A joint-only phase cannot separate any two markings with all but one pair set to their first class. Thus optimality is four copies of the local distance problem. Hamming distance at least d is necessary and sufficient under the stated errors and erasures.

For the 3d lower bound, add the three pair-distance inequalities along 0→5→7→12. Each test appears once. For the 4d−11 bound, add distances (0,5),(0,10),(5,7),(10,11): the multiplicity vector is (0,2,1,1,1,1,2,2). Its excess payment above one is at most 7+2+2=11. For impossibility beyond d=15, states 0 and 5 differ on just 15 phases globally when the other three pairs are first-class. Explicit bank multiplicities verified below attain the lower bounds for every d. These are diagnosis bounds on **modular checkpoint reports**, not observations of actual primes or a wall proof.

## Replay

Build phase downsets from the distinct killing shifts as in the eight-read certificate. A Boolean downwards zeta sweep checks all markings against their canonical local-state representative. The pure-phase checks and three explicit binary columns per pair then prove that the 6^4 canonical combinations are distinct. In the replay three signatures 110100,100110,111000 in each block distinguish the six representatives, hence all canonical combinations.

```js
const D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],P=[3,5,7,11,13];
const mod=(x,p)=>(x%p+p)%p,V=P.map(p=>new Set(Array.from({length:p},(_,j)=>(j**4+3*j)%p)));
const hit=(s,L,Q)=>L.reduce((m,d,i)=>Q.some(p=>mod(s+d,p)===0)?m|1<<i:m,0);
const shifts=Array.from({length:15015},(_,s)=>s).filter(s=>hit(s,D,P)===255)
 .map(s=>[s,hit(s,D,P.slice(0,4))|(hit(s,N,P)<<8)]);
const G=new Map();
for(let b=0;b<2145;b++){
 const A=[...new Set(shifts.filter(([s])=>P.every((p,i)=>V[i].has(mod(s-b,p)))).map(s=>s[1]))];
 const M=A.filter(x=>!A.some(y=>x!==y&&(x&y)===x)).sort((a,b)=>a-b),key=M.join();
 if(!G.has(key))G.set(key,{M,B:[]});G.get(key).B.push(b);
}
if(G.size!==186)throw Error("phase types");
const U=[0,5,7,10,11,12], map=[0,0,0,0,0,5,0,7,0,0,10,11,12,12,12,12];
function embed(z,i){return [i,i+4,i+8,i+12].reduce((s,j,k)=>s|((z>>k&1)<<j),0);}
function get(z,i){return [i,i+4,i+8,i+12].reduce((s,j,k)=>s|((z>>j&1)<<k),0);}
const canon=Array.from({length:65536},(_,x)=>Array.from({length:4},(_,i)=>embed(map[get(x,i)],i)).reduce((a,b)=>a|b,0));
const table=Array.from({length:4},()=>new Map());let joint=0;
for(const {M,B} of G.values()){
 const H=new Uint8Array(65536);M.forEach(x=>H[x]=1);
 for(let a=1;a<65536;a<<=1)for(let x=0;x<65536;x++)if(!(x&a))H[x]|=H[x|a];
 if(H.some((z,i)=>z!==H[canon[i]]))throw Error("local reduction");
 const local=table.map((_,i)=>U.map(k=>H[embed(k,i)]).join(""));
 const active=local.flatMap((v,j)=>v==="111111"?[]:[j]);
 if(active.length>1)throw Error("two active local blocks");
 if(active.length){
  const [i]=active, ts=table[i],key=local[i];ts.set(key,(ts.get(key)??0)+B.length);
  if(H.some((z,k)=>z!==H[embed(map[get(k,i)],i)]))throw Error("not a pure phase");
 }else if(H.some(z=>!z))joint++;
}
if(joint!==154)throw Error("joint type count");
const keys=["111110","110100","100110","111000","110110","111100","100100","110000"], lim=[88,7,13,13,9,9,2,2];
for(const t of table)if(keys.map(k=>t.get(k)).join()!==lim.join())throw Error("pure table");
const dist=(a,i,j)=>a.reduce((t,x,k)=>t+x*(keys[k][i]!==keys[k][j]),0);
for(let d=1;d<=15;d++){
 const x=d===1?[0,0,0,1,1,0,1,0]:d===2?[1,0,0,1,1,0,2,1]:d===3?[1,0,1,1,1,1,2,2]:
  d<=11?[0,d-4,d-2,d-2,2,2,2,2]:[0,7,d-2,d-2,d-9,d-9,2,2];
 if(x.reduce((a,b)=>a+b)!==Math.max(3*d,4*d-11)||x.some((v,k)=>v>lim[k]))throw Error("budget");
 for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)if(dist(x,i,j)<d)throw Error("distance");
}
```

Archive cues: [multiplicative Lonely Runner’s six-level miss spectrum](https://github.com/eliottcassidy2000/math/commit/5eb65d3e3716ca6a7529093459a542300c2deb61), [converse-blind tournament automata](https://github.com/eliottcassidy2000/math/commit/02d31de51e61ced69991bc3d718a8c03fe27d2b2), and [Hadwiger named even-denominator banks](https://github.com/eliottcassidy2000/math/commit/00153b1f5708f2b0b51e8f79cfd52baa86217322). Here the six levels are observed local classes, not numeric magnitudes.

## Clean adaptive diagnosis is also exactly twelve

The information bound rounds to eleven (1,296 fingerprints), but eleven are impossible even with arbitrary feedback and including all 154 jointly sensitive local-blind phase types. Here is a finite decision-tree certificate. A state is a subset X of the 1,296 canonical tuples; after querying a phase it becomes one of the two intersections with that phase's pass/fail classes. Discard queries constant on X, identify queries inducing the same unordered split, and discard a split if either child has more than 2^(remaining depth − 1) states. The recursion tries every remaining split and memoizes only certified failures. At the root and depth 11, it terminates with a failure (3,584 distinct failed states under the indicated tie ordering). The fixed 12-phase bank gives the matching upper bound. No selected phase needs rereading, since on a descendant of its own query the phase is constant.

Append this to the preceding replay:

```js
const Ntuple=6**4, reps=Array.from({length:Ntuple},(_,z)=>
 U.reduce((t,_,j)=>j<4?t|embed(U[Math.floor(z/6**j)%6],j):t,0));
const tests=[...G.values()].map(({M})=>reps.reduce((s,x,j)=>M.some(y=>(x&y)===x)?s|1n<<BigInt(j):s,0n));
const all=(1n<<BigInt(Ntuple))-1n, fail=new Set();
function count(X){
 let t=0;
 while(X){
  let y=Number(X&0xffffffffn)>>>0;
  y-=((y>>>1)&0x55555555);
  y=(y&0x33333333)+((y>>>2)&0x33333333);
  t+=Math.imul((y+(y>>>4))&0x0f0f0f0f,0x01010101)>>>24;
  X>>=32n;
 }
 return t;
}
function possible(X,d,c){
 if(c<=1)return true;
 if(!d||c>2**d)return false;
 const key=d+":"+X.toString(36);
 if(fail.has(key))return false;
 const list=[],seen=new Set(),cap=2**(d-1);
 for(const t of tests){
  const Y=X&t,Z=X^Y; if(!Y||!Z)continue;
  const u=Y<Z?Y:Z;
  if(seen.has(u))continue;seen.add(u);
  const h=count(Y);
  if(h<=cap&&c-h<=cap)list.push([Math.max(h,c-h),h,Y,Z]);
 }
 list.sort((a,b)=>a[0]-b[0]);
 for(const [,h,Y,Z]of list)
  if(possible(Y,d-1,h)&&possible(Z,d-1,c-h))return true;
 fail.add(key);return false;
}
if(possible(all,11,Ntuple)||fail.size!==3584)throw Error("eleven-read search");
```
The state set ranges over all observable classes, not just the legal marking and eight minimal owner conflicts. In particular this lower bound does not follow from the eight-intercept legality argument.
