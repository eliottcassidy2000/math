# The hole buys three residue reads, but only for exact reconstruction

This is the fixed span-498 one-hole blocker model, not a claim about consecutive primes. Start with the pinned [1,592-row triple closure](https://github.com/eliottcassidy2000/math/blob/9da898f637e9c48c726105b7de2331c3130c596f/research/gilbreath-span-498-full-triple-closure.md). A fixed read reports the residue at one named blocker prime. Where indicated, the hole is supplied correctly for free. “Bridge-capable” means incident to a triple edge joining the two pair components; it is not the pair-component label.

| Question | Clean reads | One erased read | One wrong read | One wrong plus one erased |
|---|---:|---:|---:|---:|
| Full assignment, no hole | 8 | impossible | impossible | impossible |
| Full assignment, known hole | 5 | 8 | impossible | impossible |
| Pair-component label, known hole | 1 | 2 | 4 | 8 |
| Bridge-capable, known hole | 1 | 6 | impossible | impossible |
| Bridge-capable, no hole | 5 | impossible | impossible | impossible |

In order of the rows of the table:

- The unique eight-read unconditional assignment bank is {83,89,97,101,107,113,127,137}. Each of those eight primes has a one-coordinate collision witnessing its necessity. The 47 coordinate varies but is inferred.
- The unique five-read assignment bank with the hole is {97,101,107,113,127}; restoring one known erasure takes the original eight-place bank.
- For component membership with a known hole, either 47 or 113 is enough. With one wrong report the optimal banks are exactly {47,83,97,113} and {47,89,97,113}. With one additional erasure, the two optimal size-eight banks are the varying bank minus 127 or minus 83.
- A known hole and 113 suffice to detect bridge capability. With one erasure the unique bank is {89,101,107,113,127,137}. With no hole the unique clean bank is that one minus 113.

For example, the inclusion-minimal differences between rows from opposite components **with the same hole** are the four sets {47,97,113,x}, for x in {89,101,107,137}, and the two sets {47,83,89,113,y}, for y in {107,127}. The common pair {47,113} explains the single-erasure bank. To get distance three, that pair plus 97 hits all four of the first type three times, but the second type still needs 83 or 89. A three-element bank would have to be in every difference set, whose intersection has only two elements. This is a genuine pair-of-observations obstruction: the fact that all actual crossings change the same three places does not itself identify all opposite-component aliases.

## Why the calculation is exact

For a fixed bank C and eligible rows u,v with different answers, a necessary and sufficient decoding criterion with e errors and s erasures is |C∩diff(u,v)|≥2e+s+1. If the bound fails, erase up to s disagreements and split the remainder between the two compatible corruption patterns. If it holds, two purported originals for one report could disagree in at most 2e+s places. When a correct hole is supplied, only same-hole pairs are eligible. Inclusion-minimal difference supports suffice because intersection cardinality is monotone. The nine varying places give just 512 banks. Constant places cannot improve distances.

The replay also checks all pairs at Hamming distance at most three against the rewrite edge list. The edge graph can be recovered from a decoded assignment, but distances in a coarser read-only quotient need not equal distances in this graph. The clean collision and the fault margins concern **residue reports**, not prime labels or signs in the actual Gilbreath array.

## Archive routes

- [Labeled edit cube](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/tournament-edit-cube/archive-notes.md): preserve named coordinates when passing from a cube or product of alphabets to a quotient.
- [Prime-knot and midpoint register](https://github.com/eliottcassidy2000/translations/blob/main/dirichlet-grh/prime-knot-and-midpoint-register.md): another instance in which the missing mark belongs to a specified consumer, not necessarily to whole-object recovery.
- [Gilbreath problem boundary](https://github.com/eliottcassidy2000/each-problem/blob/main/gilbreath/README.md): an exact wheel result does not give the actual suffix budget.
- [Project 11 packet-error decoder](https://github.com/eliottcassidy2000/absolute-shtuka/blob/52b6d0981068f1dce4953852552ecbca998a0f87/sources/project11-slack-error-locator-floor-sum-decoder.md) uses a determinant to buy separation in an arithmetic rectangle. Here separation is exact and combinatorial. [The fourth-order Smith counterexample](https://github.com/eliottcassidy2000/math/blob/11da2202bd22b61a6c93f81407dcbe594f5d1700/research/marked-smith-clock-first-fourth-order-in-reduced-orders.md) likewise cautions that aggregate agreement may conceal differences, but supplies no moved-residue bank here.

## Replay

Run the [pinned pair producer](https://github.com/eliottcassidy2000/math/blob/614252e2c67a6b3e3bd5996e6660f06c83cabb42/research/gilbreath-span-498-blocker-batching-exact-graph-metric.md) with the edits specified in the triple-closure note. Append the triple-closure replay through the definition of G, then append:

```js
const bank=[47,83,89,97,101,107,113,127,137];
const J=bank.map(p=>P.indexOf(p));
const hole=new Int16Array(q.length).fill(-1), bridge=new Uint8Array(q.length);
for(let i=0;i<q.length;i++)for(let d=1;d<=3;d++)for(const [t,h] of rows[i][d]){
  const j=ind.get(t);
  if(hole[j]>=0&&hole[j]!==h)throw Error("inconsistent hole");
  hole[j]=h;
  if(d===3&&(i<states.length)!==(j<states.length))bridge[i]=1;
}
const val=q.map(s=>Array.from(s,x=>x.charCodeAt(0)));
const changed=P.filter((p,j)=>val.some(a=>a[j]!==val[0][j]));
if(String(changed)!==String(bank))throw Error("unregistered varying place");
const H=Array.from({length:5},()=>new Set());
for(let i=0;i<q.length;i++)for(let j=0;j<i;j++){
  let mask=0;
  for(let k=0;k<J.length;k++)if(val[i][J[k]]!==val[j][J[k]])mask|=1<<k;
  if(pcPlaceholder(mask)<=3&&!rows[i][pcPlaceholder(mask)]?.has(q[j]))throw Error("missing Hamming edge");
  const same=hole[i]===hole[j];
  H[0].add(mask);
  if(same)H[1].add(mask);
  if(same&&(i<states.length)!==(j<states.length))H[2].add(mask);
  if(same&&bridge[i]!==bridge[j])H[3].add(mask);
  if(bridge[i]!==bridge[j])H[4].add(mask);
}
function pcPlaceholder(t){let d=0;while(t){t&=t-1;d++}return d}
const pc=[0];for(let k=1;k<512;k++)pc[k]=pc[k>>1]+(k&1);
function best(S,d){
  let b=10,A=[];
  for(let t=0;t<512;t++)if(pc[t]<=b&&S.every(s=>pc[s&t]>=d)){
    if(pc[t]<b){b=pc[t];A=[]}
    A.push(bank.filter((_,k)=>t>>k&1));
  }
  return [b,A];
}
function minimal(S){return [...S].filter(s=>![...S].some(t=>t!==s&&(s&t)===t)).sort((s,t)=>s-t)}
const ans=H.map(s=>{const S=minimal(s);return Array.from({length:Math.min(...S.map(t=>pc[t]))},(_,k)=>best(S,k+1))});
const sizes=ans.map(row=>row.map(x=>x[0]));
if(String(sizes)!=="8,5,8,1,2,4,8,1,6,5")throw Error("budget mismatch");
console.log(ans);
```
