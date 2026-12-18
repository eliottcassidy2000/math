# No width-39 bank inside any single Fano-invariant seed through scale 16

None of the supports of **any one** fully Fano-invariant nonnegative integral seed at scale at most 16 contains an unscaled nonnegative bank. The candidate unscaled bank is allowed to break all symmetry and to use arbitrary nonnegative integer weights on the support. This excludes the single-small-seed strategy, not joint supports of several seeds or unrestricted width 39.

At width 39 the target D is fixed. Every one of the 5,040 possible permutations hits a cell of demand one, as checked in the [Singer exclusion](https://github.com/eliottcassidy2000/math/blob/1db2d4f5a515978269d1e2396577fea938b693fd/research/septenary-balanced39-no-singer-sevenfold-symmetry.md), so repetitions in a scale-one candidate are impossible. The [full-group scale classification](https://github.com/eliottcassidy2000/math/blob/011b66c848bde137eaf752585313537f711812c6/research/littlewood-septenary39-invariant-denominator-eight.md) says the only relevant positive seed scales through 16 are 8, 12, 16. The seed may itself use repeated rows. Enumerate *all* those seed multisets; discard multiplicities once collecting supports. For each support run a named-cell exact cover on its individual permutation rows. If a previously rejected support contains a candidate support, that candidate is automatically rejected too.

| Seed scale | Multisets | Distinct supports | Direct tests | By containment | Exact-cover nodes |
|---:|---:|---:|---:|---:|---:|
| 8 | 12 | 12 | 12 | 0 | 102 |
| 12 | 228 | 228 | 175 | 53 | 4,847 |
| 16 | 1,842 | 1,811 | 973 | 838 | 65,011 |

Every direct search exhausted; no cap was reached. This goes beyond the [signed-target carrier test](https://github.com/eliottcassidy2000/math/blob/0c9f2a7768158a8971ace5d8bd5fd9d37ce59efd/research/septenary39-target-specific-carrier-392-and-first-seed-twelve.md), where some seed supports already carry signed D. It also does not replace the [pooled-eight exclusion](https://github.com/eliottcassidy2000/math/blob/2ff73a729879847c55622b1feed1cb41baf19d04/research/septenary39-two-outside-minimum-invariant-lifts-excluded.md), since a union can be larger than any of its members.

## Exact replay

Use the [minimum-lift compiler](https://github.com/eliottcassidy2000/math/blob/ca343eb82eeaab48f143e43f200b8b5e88fbf623/research/littlewood-septenary39-outside-all-minimum-invariant-lifts.md) through `const keys=[...C.keys()];`, before calling its first `liftCounts`. Verify the no-repeat property as a separate check before running the scale-one distinct-row solver. The seed search uses all invariant multiplicities, even though the scale-one solver tests distinct potential rows.

```js
if(perms.some(p=>!cells(p).some(k=>desired[k]===1)))throw Error("repeat test");
const O1=keys.map(k=>[...new Map(GA.map(g=>{const p=act([...k].map(Number),g);return [p.join(),p]})).values()]);
const res=[];
for(const d of [8,12,16]){
 const {solutions}=liftCounts(keys.map(k=>reps.map(i=>C.get(k)[i])),reps.map(i=>d*desired[i]));
 const uniq=[...new Set(solutions.map(S=>[...new Set(S.map(x=>x[0]))].sort((a,b)=>a-b).join(",")))];
 const u=uniq.map(x=>x.split(",").map(Number)).map(a=>[a,a.reduce((n,i)=>n+O1[i].length,0)]).sort((a,b)=>b[1]-a[1]);
 // Exclude all subcarriers of any exhausted maximal tested carrier.
 let nodes=0, cap=0, checked=0, inherited=0,max=[], yes=null;
 for(const [I,size] of u){
  let m=I.reduce((s,i)=>s|(1n<<BigInt(i)),0n);if(max.some(v=>(v&m)===m)){inherited++;continue}
  const a=exact(I.flatMap(i=>O1[i]),60000);nodes+=a.nodes;
  if(a.sol){yes={I,size,a};break;}
  if(a.halt)cap++;else{checked++;max.push(m);}
 }
 const x={d,solutions:solutions.length,uniq:uniq.length,nodes,checked,inherited,cap,yes};
 res.push(x);notify(x);if(yes)break;
}
const w=res.map(a=>[a.d,a.solutions,a.uniq,a.nodes,a.checked,a.inherited,a.cap,a.yes]);
if(JSON.stringify(w)!=="[[8,12,12,102,12,0,0,null],[12,228,228,4847,175,53,0,null],[16,1842,1811,65011,973,838,0,null]]")throw Error(JSON.stringify(w));

```

The search keeps the marks taken from the full Fano target and checks every prescribed cell. There is no assumption that the putative width-39 row set is a union of any subgroup's orbits.
