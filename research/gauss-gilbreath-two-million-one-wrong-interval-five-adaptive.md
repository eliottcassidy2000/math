# Five adaptive interval bits correct one wrong answer at the two-million seed

Use the same 2,097,152-gap fixture and ten base prime tests as [Shannon's six-pair graph](https://github.com/eliottcassidy2000/math/blob/5e18c1ea79ebda2cacf39e6e9e211b0694a3028d/research/shannon-gilbreath-two-million-exact-six-pair-omission-graph.md). Certify the actual binary row 161, without exact gap/endpoint reads or repeating any interval, despite one silently wrong interval answer. The optimum is **five adaptive attempts**, versus [six fixed checks](https://github.com/eliottcassidy2000/math/blob/3d3ae243134ea8393620c3abc6f77a0d650d1eab/research/shannon-gilbreath-two-million-tetrahedral-one-wrong-interval-bank.md). The argument certifies the actual row; a rejection is a failure to certify, not necessarily proof that the row is different.

## Strategy

Label the cuts (0,A,B,E,C,D) = (0,1094424,1319933,1319934,1319943,1319945). Each check asks whether the half-gap sum on that interval equals the reference residue modulo 3. For O=0 the expected residue is 1 for OA and OB, 2 for OC and OD; for the other intervals used below the expected residue is 1. These are precomputed from the fixture; no prime position is reported during certification.

Ask AC, AD, BC, BD in that order. Stop that sequence at its first reported mismatch. The confirming checks for each possible first mismatch, in order, are:

| First mismatch | Fresh follow-ups |
|---|---|
| AC | OA, OC, AD, BC |
| AD | OA, OD, BD |
| BC | OB, EC |
| BD | ED |

If there are no mismatches in the first four, certify. After a mismatch certify only if every follow-up agrees. Every path has at most five attempts, with no rereads. The extra cut E makes the last branch possible without asking BD again.

## Lower bound for any possible interval endpoints

The four pure two-edit witnesses at (1094423,1094424), (1319932,1319935), (1319942,1319943), (1319944,1319945) have pairwise disjoint intervals of shifted cuts. One interval can distinguish at most two of these witnesses, by its two endpoints. On the honest all-agree transcript each bad witness must be distinguished at least twice, otherwise it follows that transcript with only one lie. A hypothetical strategy of at most four attempts must therefore take exactly four honest checks and distinguish two witnesses at every check, twice per witness. Select a witness distinguished by the final check. If the actual tape lies at that last answer, the witness gives the same transcript by lying at the earlier one of its two distinguishing answers. The transcript cannot certify. This rules out four even with exact interval sums as answers and no restriction on cut placement.

## Exact finite replay

Rebuild the 555 bad cylinders at the 17 cells by the linked-wheel replay above. The cuts O,A,B,E,C,D depend on just three wheel blocks, with raw half-open index intervals [1094423,1094425), [1319932,1319936), [1319942,1319947), with respectively 2,4,8 options. Number block options lexicographically by gap word (lower gap before higher). Retaining just these three option indices in the bad cylinders and filling all unspecified ones yields 52 bad triples. Their exact description is the Boolean condition below. The displacement table is in units of 4 in prime position, so a mismatch is equivalently inequality of the two residues modulo 3. Each row was read from the corresponding reconstructed block subpath. There are no false negatives from projection: every cylinder is checked on **all** compatible option triples, not just its smallest physical edit set.

```js
const ids={O:0,A:0,B:1,E:1,C:2,D:2};
const vec={O:[0,0],A:[0,-1],B:[0,-1,-1,-1],E:[0,-1,-1,0],
           C:[0,0,0,1,1,1,1,1],D:[0,1,1,1,1,0,1,1]};
const grid=["AC","AD","BC","BD"],then=[
  ["OA","OC","AD","BC"],["OA","OD","BD"],["OB","EC"],["ED"]
];
function accepts(s,lie){
 let step=0,branch=false,queries=grid,used=new Set();
 for(let i=0;i<queries.length;i++){
  let q=queries[i];if(used.has(q))throw Error("reread");used.add(q);
  let [x,y]=q,h=c=>vec[c][s[ids[c]]];
  let mismatch=+((h(x)-h(y))%3!==0) ^ +(step++===lie);
  if(!mismatch)continue;
  if(branch)return false;
  branch=true;queries=then[i];i=-1;
 }
 if(step>5)throw Error("too many attempts");
 return true;
}
let total=0;
for(let a=0;a<2;a++)for(let b=0;b<4;b++)for(let c=0;c<8;c++){
 const bad=a===1||b===1||((b===0||b===2)&&c>=2);
 if(!bad)continue;
 total++;
 for(let i=-1;i<5;i++)if(accepts([a,b,c],i))throw Error("false accept");
}
for(let i=-1;i<5;i++)if(!accepts([0,0,0],i))throw Error("true reject");
if(total!==52)throw Error("projection");
```

With no errors there are exactly six optimal two-interval banks: A paired with C or D and the other right cut paired with any of 1319933, 1319934, 1319935. This and the five-attempt result are for the fixed final-prefix wheel, not for an unknown future endpoint or all possible prime prefixes.

## The 22 optimal fixed noisy banks; two announced erasures

A six-interval one-lie bank must spend all 12 endpoint incidences on the four disjoint witness ranges, exactly three per range. Thus all its distinct edges connect different ranges among {A}, {B,E,F}, {C}, {D}, with F=1319935. The shifts on the middle block at E and F are respectively [0,−1,−1,0] and [0,−1,0,0]. Enumerating six-edge subsets of this small multipartite graph, requiring degree three per range and at least three mismatches on each of the 52 bad triples, gives **exactly 22** fixed optimal banks. This includes the tetrahedron on A,B,C,D. Necessity of the enumeration domain uses the endpoint lower bound, not a restriction imposed on available instruments.

For **two announced erasures**, exactly **five adaptive attempts** suffice and are necessary, compared with six fixed. Try AC; if erased, try AD. A received long check has three possible short partners, since any middle cut B,E,F works at the other right cut. Try the partners in turn. If both long checks are erased, spend the remaining three checks on OA, BC and BD. All four original offsets are then forced to zero: OA pins A, and the two opposite-sign comparisons with B pin B,C,D.

For a four-attempt lower bound, any branch spending two erasures can only have two successful reports and hence must use one of the six classified honest banks. The graph of those banks is two disjoint three-leaf stars, centered at AC and AD. If the initial check is a leaf, allow it to pass, then erase its sole mate and another report. If it is outside the two stars, allow it to pass and erase two other reports. In either case the two surviving reports cannot form an honest bank. If the first check is a center, erase it, then erase the remaining center if queried (or any other check if it is never queried). Again no surviving honest bank is possible. The argument allows arbitrary endpoints.
