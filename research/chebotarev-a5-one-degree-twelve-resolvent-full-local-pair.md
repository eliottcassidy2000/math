# One degree-12 resolvent reads the full A5 local subgroup pair

The [small-resolvent ledger](https://github.com/eliottcassidy2000/absolute-shtuka/blob/db28e39cf78e595aa5277a51ef76ba3126d480a7/research/chebotarev-a5-ramified-ledger-from-small-resolvent-splitting.md) used degrees 5, 6 and 12 to distinguish particular corrections. In fact degree 12 **alone** identifies the simultaneous A5-conjugacy class of the decomposition/inertia pair (D,I) at any finite prime. No transitive resolvent of lower degree can do so even if the goal is only to read the corrections, when given the splitting pattern alone, without auxiliary prime or conductor data. No Frobenius generator is recovered by this assertion.

## Complete table

Take H a Sylow 5-subgroup. Each prime in the degree-12 field corresponds to one D-orbit on A5/H; its residue degree is the number of I-orbits there, and its ramification index is their common size. At finite primes D is solvable and proper, and I is normal with cyclic quotient. The table includes all abstract proper pairs with this quotient property, whether or not a pair is realized over a specified local field.

A superscript in the last column denotes multiplicity, not a power.

| D | I | Splitting in degree 12 |
|---|---|---|
| 1 | 1 | (1,1)^12 |
| C2 | 1 | (1,2)^6 |
| C2 | C2 | (2,1)^6 |
| C3 | 1 | (1,3)^4 |
| C3 | C3 | (3,1)^4 |
| C5 | 1 | (1,1)^2 (1,5)^2 |
| C5 | C5 | (1,1)^2 (5,1)^2 |
| V4 | C2 | (2,2)^3 |
| V4 | V4 | (4,1)^3 |
| S3 | C3 | (3,2)^2 |
| S3 | S3 | (6,1)^2 |
| A4 | V4 | (4,3) |
| A4 | A4 | (12,1) |
| D10 | C5 | (1,2) (5,2) |
| D10 | D10 | (2,1) (10,1) |

**Derivation.** For D not containing an element of order five, the action is free, since a point stabilizer intersects D trivially. Every entry is then (|I|,[D:I]) with multiplicity 12/|D|. For C5 and D10, a Sylow five-group fixes exactly two points: its normalizer has order 10, and the two points correspond to the cosets of H in its normalizer. The remaining ten points form two free C5-orbits, or one free D10-orbit. D10 swaps the fixed pair, giving the last two rows. The subgroups and nested-pair conjugacy assertion can be checked by the attached full enumeration. Within V4 its three C2 subgroups are conjugate under its A4 normalizer; no other row has a choice of I after D is fixed. The table has no repeated row. The four corrections consequently have fingerprints (2,2)^3, (3,2)^2, (1,2)(5,2), and (4,3), respectively.

**Minimality and the missed mark.** The only smaller nontrivial transitive indices are 5, 6 and 10. On each, C5 and its D10 normalizer have the same orbits: 5 (letters), 1+5 (Sylow five-groups), and 5+5 (edges and diagonals of a pentagon). So (C5,C5), (D10,C5) and (D10,D10) give identical patterns on every one of the smaller actions, even together. This is the [ramified Frobenius atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/ramified-frobenius/README.md) distinction between preserving an inertia mark and retaining only its shadow: here the extra two-point orbit switches on the quotient read. Another exact failure: the two order-five inverse classes still cannot be distinguished, since replacing a generator by a coprime power does not change *any* permutation cycle type. This calculation neither changes the analytic abelian estimate nor verifies the Lean proof.

## Exhaustive independent replay

The script enumerates 59 subgroups, 125 labeled proper pairs, and all signatures of all transitive actions. The 15 signatures in degree 12 equal the number of simultaneous conjugacy classes; compare the complete table above.

```js

const perm=a=>a.length?a.flatMap((v,i)=>perm(a.filter((_,j)=>i!==j)).map(b=>[v,...b])):[[]];
const G=perm([0,1,2,3,4]).filter(a=>a.reduce((s,v,i)=>s+a.slice(i+1).filter(w=>w<v).length,0)%2===0);
const ix=new Map(G.map((v,i)=>[v.join(""),i]));
const M=G.map(a=>G.map(b=>ix.get(b.map(x=>a[x]).join(""))));
const o=G.map((_,a)=>{let n=1,p=a;while(p){p=M[p][a];n++}return n});
const sub=(H,g)=>{let a=[...H], s=new Set(a);for(let i=0;i<a.length;i++)for(let b of [...H,g]){let c=M[a[i]][b];if(!s.has(c)){a.push(c);s.add(c)}}return a.sort((a,b)=>a-b)};
const key=a=>a.join(",");const subs=[[0]], seen=new Set(["0"]);for(let i=0;i<subs.length;i++)for(let g=1;g<60;g++)if(!subs[i].includes(g)){let a=sub(subs[i],g),k=key(a);if(!seen.has(k)){seen.add(k);subs.push(a)}}
const inv=M.map(v=>v.indexOf(0)); const conj=(H,g)=>H.map(h=>M[M[g][h]][inv[g]]).sort((a,b)=>a-b);
const srep=subs.filter(H=>M.every((_,g)=>key(H)<=key(conj(H,g))));
const pairs=[];
for(let D of subs)for(let I of subs)if(I.every(x=>D.includes(x))&&D.every(g=>key(conj(I,g))===key(I))&&D.some(g=>sub(I,g).length===D.length)&&D.length<60)pairs.push([D,I]);
function sig(H,D,I){
 const c=[], map=[];for(let g=0;g<60;g++)if(map[g]===undefined){for(let h of H)map[M[g][h]]=c.length;c.push(g)}
 const read=[],vis=new Set();for(let j=0;j<c.length;j++)if(!vis.has(j)){const orb=D.map(d=>map[M[d][c[j]]]);orb.forEach(x=>vis.add(x));let e=new Set(I.map(i=>map[M[i][c[j]]])).size;read.push(e+":"+new Set(orb).size/e)}
 return read.sort().join(",")
}
const types=[[4,2,2],[6,3,2],[10,5,2],[12,4,3]];
const tp=(D,I)=>types.findIndex(([d,i,m])=>D.length===d&&I.length===i&&(d!==4||!D.some(x=>o[x]===4)));
const out=srep.map(H=>{const banks=new Map();for(let [D,I] of pairs){let s=sig(H,D,I),t=tp(D,I);if(!banks.has(s))banks.set(s,new Set());banks.get(s).add(t)}return {deg:60/H.length, n: banks.size, t:[0,1,2,3].map(t=>[...banks].filter(([s,b])=>b.has(t)).map(([s,b])=>[s,[...b].sort()]))}});
console.log(JSON.stringify({subgroups:subs.length,pairs:pairs.length,out}));

```
