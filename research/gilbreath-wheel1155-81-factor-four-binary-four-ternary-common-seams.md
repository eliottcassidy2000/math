# The exact factor 81 between wheel1155 second- and third-row maxima

Euler's pinned maximizing witnesses give [1,179,648 at row two](https://github.com/eliottcassidy2000/math/blob/0b51ce4daf8984fad3eb98c4a78b14613402f31b/research/euler-gilbreath-five-symbol-wheel1155-second-row-1179648.md) and [95,551,488 at row three](https://github.com/eliottcassidy2000/math/blob/bf623f89f3682569e54040cd9f7d68b52f35697a/research/euler-gilbreath-five-symbol-wheel1155-third-row-95551488.md). The factor 81 has a precise geometric explanation, not merely a numerical factorization.

**Theorem (the two supplied maximizing fibers).** The second-row fiber factors at its mandatory boundary states as 17 independent binary registers and two independent ternary registers. The third-row fiber factors as 17 binary and six ternary registers. More strongly, there are **84 common physical seam spans** in their two path graphs. Between those seams the only changes in the count factors are:

- four previously unique/register-capped pieces acquire a factor **2**;
- four binary pieces expand by a factor **3/2**, each literally adding the missing permutation 353 to the two permutations 335 and 533, with its fixed neighboring suffix.

Consequently the global factor is (2·3/2)^4=81, and the four ternary expansions are all visible at exact named physical locations. There is no need to pretend the two entire raw-word families are nested: their first prefixes differ in length, and three of the four binary acquisitions change their local raw patterns. The common spans, not the row indices, are the correct comparison frame.

## Common physical seams

Start counting span at the shared state residue541, after the initial prefix of span7. Both tails spend 618 and end at residue622. Since 618<1155 and 2 is a unit mod1155, every intermediate residue identifies its exact cumulative span within this range. No different winding can alias a seam.

Here are precisely the eight intervals whose factors differ. The second- and third-row columns give all their local raw-gap choices in the respective full maximizing fiber:
```
span      row 2                 row 3
23..35    345                   15132,33132
165..180  3354,5334             3354,3534,5334
210..228  53334                 35343,53343
270..288  33534,53334           33534,35334,53334
333..348  3354,5334             3354,3534,5334
396..408  534                   354,534
438..453  3354,5334             3354,3534,5334
584..618  435432454,435454234   1335343354,1335343534,
                                1515343354,1515343534
```
The products of the local ratios are exact. At the other common-seam intervals the path-count factors agree (13 intervals have equal nontrivial factors; all remaining intervals are unique).

This is the finite equal-span analogue of the 3→4 register expansion on [wheel105](https://github.com/eliottcassidy2000/math/blob/fedae696e7ce113866dbb77f5660732402ea77ce/research/gilbreath-five-symbol-wheel105-sharp-fourth-row-clock-29.md). The all-depth Euler-factor distinction is visible as a Cartesian product of local path components, not as a fitted statistic. In fact both layered graphs have width at most 3 after co-restricting to the prescribed endpoint and labels. The large integral multiplicities are produced by successive small independent fibers, not a large simultaneous state space.

## Proof and exact replay

For a fixed labelled observation, the layered path graph has states given by the genuine current residue and marked right-edge entries. Compute forward path counts F_t and backward counts B_t from the prescribed endpoints. Retain a state at layer t iff both counts are positive. Every layer whose retained state set has size one is mandatory; every complete path passes through it. Between two adjacent mandatory cuts, paths can be chosen independently because the actual state, not merely its dimension or residue, is the joined boundary. The local count is the ratio of the forward counts at the two cuts.

Compare the mandatory cuts of the two graphs by their true cumulative span from 541. A cut can have different layer indices in the two graphs, which is why matching by time would be incorrect. Since the full pinned span is shorter than the wheel modulus, the residue determines that span uniquely. The ratios on the common cuts and the literal local choices above give the claim.

```js
function autom(W,r){const ok=x=>x%3&&x%5&&x%7&&x%11,V=Array.from({length:W},(_,i)=>i).filter(ok);let S=[],seen=new Set();function go(p,E,k){if(k===r){let x=[p,...E];if(!seen.has(x.join())){seen.add(x.join());S.push(x)}return}for(let g=1;g<=5;g++){let q=(p+2*g)%W;if(!ok(q))continue;let e=[g],x=g;for(let y of E)e.push(x=Math.abs(x-y));go(q,e,k+1)}}for(let p of V)go(p,[],0);let id=new Map(S.map((x,i)=>[x.join(),i])),T=S.map(([p,...E])=>{let a=Array.from({length:5},()=>[]);for(let g=1;g<=5;g++){let q=(p+2*g)%W;if(!ok(q))continue;let e=[g],x=g;for(let y of E)e.push(x=Math.abs(x-y));a[e.pop()].push(id.get([q,...e].join()))}return a});return {S,T}}

const W=1155, specs=[
 {d:2,w:"00110011000302201011001100110011003000303031011210011001101201011000003003101120110100110121010211013003000001101201011001100121101303030003001100110011001101200030001100110",st:"541,4,1",en:"622,4,1"},
 {d:3,w:"00111112021002320111121111111010101033321123321101110101010111111121011233211012111111101011101211330032110121111111010101011101123333300331121110101010101112023200120211111",st:"541,4,2,1",en:"622,4,1,1"}
];
const span=r=>((r-541+W)%W*578)%W; // 578 is the inverse of 2 modulo 1155.
const data=[];
for(let f of specs){
 let {S,T}=autom(W,f.d),id=new Map(S.map((x,i)=>[x.join(),i])),s=id.get(f.st),e=id.get(f.en),F=[new Map([[s,1]])],R=Array(f.w.length+1);
 R[f.w.length]=new Map([[e,1]]);
 for(let j=0;j<f.w.length;j++){
  let M=new Map();for(let [i,a] of F[j])for(let v of T[i][+f.w[j]])M.set(v,(M.get(v)||0)+a);F.push(M);
 }
 for(let j=f.w.length-1;j>=0;j--){
  let M=new Map();for(let i of F[j].keys()){let c=T[i][+f.w[j]].reduce((s,v)=>s+(R[j+1].get(v)||0),0);if(c)M.set(i,c)}R[j]=M;
 }
 let cuts=new Map(),factors=[];
 for(let j=0;j<=f.w.length;j++){let q=[...R[j].keys()];if(q.length===1){let i=q[0];cuts.set(span(S[i][0]),{t:j,i,count:F[j].get(i)})}}
 let cs=[...cuts.values()];for(let i=1;i<cs.length;i++){let a=cs[i].count/cs[i-1].count;if(a>1)factors.push(a)}
 data.push({f,S,T,cuts,factors,total:F.at(-1).get(e),width:Math.max(...R.map(x=>x.size))});
}
if(data.map(x=>x.total).join()!=="1179648,95551488"||data.map(x=>x.width).join()!=="3,3")throw Error("fiber");
if(data.map(x=>x.factors.filter(a=>a===2).length).join()!=="17,17"||data.map(x=>x.factors.filter(a=>a===3).length).join()!=="2,6")throw Error("local factors");
const [A,B]=data,common=[...A.cuts.keys()].filter(x=>B.cuts.has(x)).sort((a,b)=>a-b),changed=[];
if(common.length!==84)throw Error("seams");
for(let j=1;j<common.length;j++){
 let u=common[j-1],v=common[j],a=A.cuts.get(v).count/A.cuts.get(u).count,b=B.cuts.get(v).count/B.cuts.get(u).count;
 if(a===b)continue;
 let words=[];
 for(let D of data){let x=D.cuts.get(u),y=D.cuts.get(v),w=D.f.w.slice(x.t,y.t),L=[];
  function rec(t,i,p){if(t===w.length){if(i===y.i)L.push(p);return}for(let k of D.T[i][+w[t]])rec(t+1,k,p+D.S[k][1])}
  rec(0,x.i,"");words.push(L);
 }
 changed.push({u,v,ratio:b/a,second:words[0],third:words[1]});
}
if(changed.length!==8||changed.reduce((s,x)=>s*x.ratio,1)!==81)throw Error("factor81");
console.log(changed);
```

The independent gluing here holds for these specific labelled maximizing witnesses, not for arbitrarily chosen equal-size fibers or full exit-only equivalence. Nor does it imply either synthetic fiber is realized by consecutive primes.
