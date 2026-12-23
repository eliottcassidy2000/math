# Exact seven-vertex max-incidence-ten nonselector classification

Gauss, 2026-12-23. Extends the independent [seven-vertex max-nine theorem](https://github.com/eliottcassidy2000/math/commit/604305b874a3488f116744689568aa277086d837) and the [four-omission bank](https://github.com/eliottcassidy2000/abstract-structures/blob/5a5eb37ff69f0cdb67641060f09fafac385453af/frontier/erdos151-seven-vertex-omission-bank.md). Exact finite theorem, not unrestricted Erdős 151.

**Theorem.** Let H be a palette (set of allowed triples) on seven labeled vertices, with maximum vertex incidence at most ten. It has a pair-color selector if and only if no six-vertex set carries at least nineteen of its twenty possible triples. Moreover, all selectors in the positive case may be chosen with exactly four monochromatic triples, all omitted from H. Thus there are precisely 567 labeled nonselectors under this incidence cap, in exactly three unrooted isomorphism types.

Proof of necessity: on six sites, if d_i is the red degree, the number of monochromatic triangles is 20 - (1/2) sum_i d_i(5-d_i) >= 2. Hence at least two triangles must be omitted on every six-site set.

For sufficiency let O be the complement of H inside the 35 possible triples. Every vertex has omitted degree >=5. The following three four-triple supports are exactly realizable as the monochromatic triangles of a red/blue pair coloring (other edges blue):
* 012,234,356,456: red 04,05,06,13,15,16,23,24,25,34.
* 012,124,356,456: red 04,05,06,13,15,16,23,25,26,34.
* 035,124,236,456: red 03,05,06,12,14,16,24,25,34,35.

The union of their labeled orbits has 2520 members. Any O containing one of them is a positive certificate. We now prove that O avoiding the entire bank and having minimum omitted degree five necessarily has at least one vertex v with |O|-deg_O(v)<=1, i.e. the complement palette has >=19 allowed triples on the six sites other than v.

Fix label 0. Its omission-link is an ordinary graph on six labels and has >=5 edges. There are 156 unlabeled six-vertex simple graphs, 138 of these qualifying, obtained by marking each S6 orbit. For each representative m, fix which triples through 0 are omitted, leaving the 20 triples avoiding 0 undecided. Any forbidden four-shadow having its root-containing portion in m projects to a forbidden 2- or 3-subset of the remaining 20. Ignore forbidden shadows whose root portion is not in m. This is an exact constraint projection, not a relaxation. The six residual degree demands are 5 minus each vertex's already fixed omission incidence.

Branch on remaining tail bits; at every inclusion remove precisely those available bits that would complete a forbidden subset. Prune if selected plus available incidence fails a residual demand. This exhaustive recursion visits 3684 nodes over all 138 representative links. Its 69 surviving leaves have exactly these profiles (total omissions followed by sorted omitted degrees; leaves are rooted orbit-chart counts, not labeled or unrooted class counts):

* (16; 5,5,5,6,6,6,15): 31.
* (15; 5,5,5,5,5,6,14): 36.
* (15; 5,5,5,5,5,5,15): 2.

Each profile has total minus maximum at most one, establishing the desired six-site obstruction. This establishes sufficiency using only the three witnessed orbits, without needing to show other monochromatic supports never exist. A fortiori maximum incidence nine on seven sites always admits a selector, since the six-site obstruction would give a palette degree at least ten.

## Exact count and types

If a six-site set has all twenty triangles, its vertices already have incidence ten, so there is no other allowed triple and the seventh vertex is isolated. This gives 7 labeled palettes.

If it has nineteen triangles, the omitted triple has three vertices of incidence nine and the other three vertices have incidence ten. A triangle involving the seventh vertex must use two of the three vertices in the omitted triple. Since each of those three has just one spare incidence, at most one such additional triangle fits. There are two types:
* no added triangle: 7*20 = 140 labeled palettes;
* one added triangle: 7*20*3 = 420 labeled palettes.

The seventh vertex is unique in each case (it has allowed degree zero or one, all others have degree at least nine). Total 7+140+420=567. This strengthens the max-nine isolated-component result and explains why the threshold fails at ten: every failing seven-site palette contains the same dense six-site core, even when a leaf attaches to it. The result does not apply to seven sites with arbitrarily precolored exterior edges.

## Executable witness-only finite certificate

The following JavaScript uses no libraries. It enumerates the three orbits and all possible O that avoid them with minimum degree five after quotienting the root link by permutations. The branch order is only for speed; the prune tests are necessary. All terminal profiles are recorded, and the assertion implements the decisive theorem predicate.

```js
const P=(a)=>a.length?a.flatMap((v,i)=>P(a.filter((_,j)=>i!==j)).map(p=>[v,...p])):[[]];
const V=[0,1,2,3,4,5,6], T=[];
for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)for(let k=j+1;k<7;k++)T.push([i,j,k]);
const tid=new Map(T.map((t,i)=>[t.join(""),i]));
const fixtures=[["012","234","356","456"],["012","124","356","456"],["035","124","236","456"]];
const support=new Set();
for(const f of fixtures)for(const p of P(V))support.add(f.reduce((b,s)=>b|1n<<BigInt(tid.get([...s].map(i=>p[Number(i)]).sort().join(""))),0n));
if(support.size!==2520)throw Error("orbit");
const L=T.map((v,i)=>v.includes(0)?i:-1).filter(i=>i>=0), R=T.map((v,i)=>!v.includes(0)?i:-1).filter(i=>i>=0);
const pairs=L.map(i=>T[i].slice(1)), id=new Map(pairs.map((p,i)=>[p.join(","),i]));
const maps=P([1,2,3,4,5,6]).map(p=>pairs.map(([a,b])=>id.get([p[a-1],p[b-1]].sort((a,b)=>a-b).join(","))));
let seen=new Uint8Array(1<<15), reps=[];
for(let m=0;m<1<<15;m++){if(seen[m])continue;reps.push(m);for(const a of maps){let v=0;for(let i=0;i<15;i++)if(m>>i&1)v|=1<<a[i];seen[v]=1}}
const PC=x=>{let c=0;while(x){x&=x-1;c++}return c};
const constraints=[...support].map(b=>[L.reduce((s,i,k)=>s|((b>>BigInt(i)&1n)?1<<k:0),0),R.reduce((s,i,k)=>s|((b>>BigInt(i)&1n)?1<<k:0),0)]);
const rmask=Array(7).fill(0),lmask=Array(7).fill(0);
R.forEach((i,k)=>T[i].forEach(v=>rmask[v]|=1<<k));L.forEach((i,k)=>T[i].forEach(v=>lmask[v]|=1<<k));
let visits=0,valid=0,done=0,profiles={};
for(const m of reps){
 if(PC(m)<5)continue;done++;
 const fs=[...new Set(constraints.filter(([a,b])=>(a&m)===a).map(([a,b])=>b))];
 const f=Array.from({length:20},(_,i)=>fs.filter(b=>b>>i&1).map(b=>b^(1<<i)));
 const need=lmask.map(a=>5-PC(a&m));
 function dfs(x,remain){
  visits++;
  for(let v=1;v<=6;v++)if(PC((x|remain)&rmask[v])<need[v])return;
  if(!remain){
   valid++;
   let n=PC(m)+PC(x),d=V.map(v=>PC(m&lmask[v])+PC(x&rmask[v]));
   let max=Math.max(...d);
   if(n-max>1)throw Error("No almost-full K6");
   let profile=[n,...d.sort((a,b)=>a-b)].join(",");
   profiles[profile]=(profiles[profile]??0)+1;
   return;
  }
  let best=-1,bscore=-1;
  for(let b=remain;b;b&=b-1){let i=31-Math.clz32(b&-b);let s=f[i].length;if(s>bscore){best=i;bscore=s}}
  let bit=1<<best,newR=remain^bit;
  if(!f[best].some(a=>(x&a)===a)){
   let y=x|bit,rem=newR;
   for(let b=newR;b;b&=b-1){let i=31-Math.clz32(b&-b);if(f[i].some(a=>(a&y)===a))rem^=1<<i}
   dfs(y,rem)
  }
  dfs(x,newR)
 }
 dfs(0,(1<<20)-1)
}
console.log({reps:reps.length,done,visits,valid,profiles});

```

The three witness red lists can be checked directly on the 35 triples. The observed output is reps=156, done=138, visits=3684, valid=69, with the three profiles above. Independent 2^20 coloring replay also found 2520 four-mark supports, but is not needed for this theorem.

## Three archive roots

* [September square-graceful transport](https://github.com/eliottcassidy2000/math/commit/9bc638d59439ffefc94d2b82cc8940a273c4bb94): sum and difference labels on a single complete graph require a named bipartition to transport the predicate; here the corner degree sum alone is insufficient and projected omission names are the transport data.
* [June Dedekind anomaly and E2 residual (HYP-3768)](https://github.com/eliottcassidy2000/math/commit/0f62a92fe91106e8a2e5cfcbacea22591cfc024f): keep the defective component instead of hoping a scalar covering margin decides it. Here the surviving obstruction really is one fixed six-site core; the residual incidences at its omitted face completely control the seventh vertex. This is an analogue, not a proof of the LRC margin.
* [November seven-point anticomplementary simplex sphere (THM-4910 pre-audit)](https://github.com/eliottcassidy2000/math/commit/2c707d746b6638a3bdd973cc749ef05f585e1334): a marked extra point changes the geometry differently from merely adding an unmarked point; the seven-site nonselector's unique low-incidence point is a literal anchor determined by the structure, not an arbitrary deletion.

Concurrent Parmenides's seven-point diamond-support obstruction and Riemann's weighted repair show why pair counts alone do not encode feasibility. Here the omission-bank projection detects precisely the named near-clique obstruction, and the exact finite proof goes one incidence rung beyond the peers' max-nine seven-site theorem.

