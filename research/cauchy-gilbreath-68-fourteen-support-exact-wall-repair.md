# Exact wall repair for the 14-gap supports of the 68-gap catalog

[Neményi's support quotient](https://github.com/eliottcassidy2000/math/blob/45892f41fc96120feed0363fa79c0705a8672bcf/research/nemenyi-gilbreath-68-gap-fourteen-support-quotient.md) retains just the indices carrying gap 14. Here each receipt contains the span, forced start phase through 23, and the whole clipped **integer** absolute-difference row at one depth d. A side query reads whether one named original gap equals 14 (one binary bit, indices start at 1). A fixed query bank must work for every receipt.

**Exact fixed cost:** zero at d=0; four at d=1,2; and six at every depth from 3 through 67. One optimal six-index bank is
```
7, 14, 23, 45, 55, 61.
```
To tolerate one wrong side report, the corresponding fixed costs are 0,12,18 when independent rereads are allowed. If each index is read at most once, one-error recovery is impossible as soon as depth one. The receipt itself is trusted. This recovers the **support only**, not the remaining gap labels.

## Exact conflict constraints

For each pair of admissible words with equal receipt and different support, take their symmetric difference of supports. The bank must intersect every such set. For d=1,2 the inclusion-minimal conflicts are
```
{13,14}, {23,24}, {45,46}, {55,56}.
```
For 3<=d<=67 they are
```
{7,8}, {13,14}, {14,15}, {23,24},
{45,46}, {54,55}, {55,56}, {61,62}.
```
These are six disjoint components: four edges and two 3-vertex paths. Each component forces one read, and the centers of the two paths are forced at the optimum. Thus exactly 16 six-index banks attain the bound. Correcting one lie needs distance at least three on each conflict: choose one disjoint edge per component to force 18 reads, and triple an optimal bank to attain it. Reviewing only one coordinate in any given pair at most once caps its attained distance at two; this proves the no-reread obstruction.

The family of conflicts grows monotonically with depth because equal integer rows stay equal on the next step. It is enough to compare the exact conflict families at 1 versus 2 and at 3 versus 67; the replay confirms equality at both endpoint pairs. At depth 67 the ten receipts contain respectively eight sets of four supports and two sets of three. The numerical agreement of the fixed budget at early and late depths is not an assertion that all full-word fibers coincide.

## Archive transfers

- [Tournament cyclic-deck block fibers](https://github.com/eliottcassidy2000/math/blob/d1060649fc18cde951d480c5a8f62e1e398fdda3/research/tournament_c3_block_fiber_shuffle_and_queries_20261214.md): a query panel must hit competing lifts by named coordinates. Keeping only the count of lifts loses the two compulsory path centers.
- [Exact integer Rule 90 reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/19bda15ea27e6102f3a4a6203cc81f50e1f1cad3/abstract-concepts/gilbreath-odd-cap-seven-four-step-integer-rule90.md): the late integer array keeps a binary lane, not the original gap alphabet. The conflict computation here uses the actual integer rows and does not assume the early reduction.
- [Nine-switch cores](https://github.com/eliottcassidy2000/math/blob/94c7865a67aedcd4d0ac80bd856a7926c11162f1/research/weil-gilbreath-cap-seven-68-core-switch-pairs-and-clauses.md): the named alternative sites provide the right carrier. Projecting to 14-support turns the larger switch description into explicit two-site conflicts.

## Replay

Run the pinned support-quotient replay through its definition of W (stop before declaring groups), then append:

```js
const ids=(x)=>[...Array(68).keys()].filter(i=>x>>BigInt(i)&1n).map(i=>i+1).join(",");
const pc=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
const R=W.map(w=>{
 const g=w.slice(1).map((x,i)=>x-w[i]), a=w.map(x=>x-w[0]);
 const phase=P.map(p=>{
  const S=new Set(a.map(x=>x%p)),missing=[...Array(p).keys()].filter(i=>!S.has(i));
  if(missing.length!==1)throw Error("phase");
  return missing[0];
 });
 return {key:a.at(-1)+"|"+phase.join(),row:g,
  mask:g.reduce((z,x,i)=>x===14?z|1n<<BigInt(i):z,0n)};
});
let early="",late="";
for(let d=0;d<=67;d++){
 if([0,1,2,3,67].includes(d)){
  const M=new Map(),E=new Set(),hist={};
  for(const {key,row,mask} of R){
   const k=key+"|"+row.join();if(!M.has(k))M.set(k,new Set());M.get(k).add(mask);
  }
  for(const S of M.values()){
   const a=[...S];hist[a.length]=(hist[a.length]||0)+1;
   for(let i=0;i<a.length;i++)for(let j=0;j<i;j++)E.add(a[i]^a[j]);
  }
  const all=[...E].map(ids).sort().join(";");
  const constraints=[...E].sort((a,b)=>pc(a)-pc(b)).filter((x,i,a)=>!a.slice(0,i).some(y=>(x&y)===y)).map(ids).sort().join(";");
  const e=["13,14","23,24","45,46","55,56"];
  const f=e.concat(["7,8","14,15","54,55","61,62"]);
  if(constraints!==(d===0?"":(d<=2?e:f).sort().join(";")))throw Error("constraints "+d);
  if(d===1)early=all;if(d===3)late=all;
  if(d===2&&early!==all||d===67&&late!==all)throw Error("monotone ledger");
  if(d===67&&(hist[3]!==2||hist[4]!==8||M.size!==10))throw Error("last fibers");
  console.log({d,constraints,hist});
 }
 for(const x of R)x.row=x.row.slice(1).map((v,i)=>Math.abs(v-x.row[i]));
}
```

This is for the complete finite **admissible** catalog, not a claim that a 68-gap word occurs among consecutive primes.
