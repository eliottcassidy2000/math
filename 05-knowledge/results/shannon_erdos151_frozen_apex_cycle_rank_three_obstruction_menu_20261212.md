# All minimal frozen-apex obstructions through cycle rank three

This continues the tetrahedral link theorem and [Nemenyi's theta and corridor analysis](https://github.com/eliottcassidy2000/math/blob/3283863a39b4b457c7c8c580f9bc66800c1e47e9/05-knowledge/results/nemenyi_erdos151_frozen_apex_bipartite_corridors_and_theta_20261212.md). It describes frozen extension, not unrestricted Erdős #151.

**Theorem (exact finite kernel classification).** Let F be a frozen two-colored link. If every component has cycle rank at most three, then nonextension contains an edge-minimal obstruction from this list, up to subdivision with the shown path parities. Conversely a listed obstruction with its failing colors prevents extension anywhere it occurs.

| Rank | Reduced multigraph | Necessary and sufficient length signature for some failure | Bad frozen words on a link of that exact shape, with that signature, using every path |
|---:|---|---|---:|
| 2 | Two loops at one vertex | Both loops odd | 2 |
| 2 | Two loops joined by a single path | Both loops odd; joining path any parity | 2 |
| 3 | Four parallel paths | Two even, two odd | 4 |
| 3 | A triangle with two adjacent sides doubled | On each doubled side, one even and one odd; single side any parity | 2 |
| 3 | K4 | All four triangular face lengths odd | 6 |

The fourth row is distinct: the two opposite-parity corridors, sharing a junction, can force a spoke at each **outer** terminal. The closing single corridor forbids precisely that forced pair. None of the five corridors can be omitted in the minimal witness. For example, use lengths 2 and 3 for the parallel pairs and length 2 for the closing corridor; this realizes a triangle-free link.

## Proof of completeness

Choose an inclusion-minimal subset of link edges whose spoke assignment is impossible. It is connected (otherwise one component already fails) and has no degree-one vertex (attach a leaf after solving the rest). A component of degree two everywhere is a cycle, which never fails by itself. Suppress degree-two vertices, retaining each maximal path as a named edge of a connected multigraph, allowing loops and parallel edges. A nonalternating path has no terminal restriction and is therefore impossible in a minimal witness. An alternating path of length L forbids a unique ordered pair (a,a xor p), p=L−1 mod 2, where a is the first frozen bit. For a loop an odd path thus forbids a single bit and an even path has no effect.

For a kernel of rank r on n vertices there are n+r−1 edges and all degrees are at least three, so n≤2r−2. Cycle rank cannot increase in a subgraph. With r≤3 there are at most four vertices and six paths to check. The replay below enumerates each multigraph up to vertex permutation, every path signature, every first-bit assignment, and every terminal assignment. For an impossible formula, a clause is indispensable exactly when there is an assignment violating it and no other. The scan retains only systems where **every** clause is indispensable, so it does not count a larger kernel carrying a smaller obstruction as a new type. At ranks two and three it produces the five rows above, with respectively 1, 2, 6, 8, 8 named parity signatures on the representatives.

The double-double triangle row can also be read without search. For two paths between a given pair of endpoints, opposite forbidden XORs imply the two prohibited pairs agree in exactly one coordinate, hence the combined restriction is a pin on that endpoint. Choose the pin positions at the two outer endpoints, and the final edge needs to forbid exactly their pair. There are two choices, since the closing edge XOR is fixed. Each of the five clauses is indispensable: deleting the closing clause clears the conflict; deleting one of the paired clauses permits the affected outer bit to flip by a choice of the shared central bit. The replay shows this is the only minimal mechanism on that kernel.

The counts in the last column count only failures using every path. Larger kernels can also contain the rank-two patterns, and these may overlap; do not add the table entries to count failures on an arbitrary link.

```js
function scans(rank){
 const out=[];
 for(let n=1;n<=2*rank-2;n++){
 const m=n+rank-1, P=[];for(let i=0;i<n;i++)for(let j=i;j<n;j++)P.push([i,j]);
 const perms=[];function po(p){if(p.length===n){perms.push(p);return;}for(let j=0;j<n;j++)if(!p.includes(j))po([...p,j]);}po([]);
 const seen=new Set(), C=[];
 function leaf(){
 const deg=Array(n).fill(0);
 C.forEach(([i,j])=>{deg[i]++;deg[j]++;});
 if(Math.min(...deg)<3)return;
 const R=new Set([0]);for(let a=0;a<n;a++)for(const [i,j] of C){if(R.has(i)||R.has(j)){R.add(i);R.add(j);}}
 if(R.size<n)return;
 const pidx=(i,j)=>i*n+j, key=p=>C.map(([i,j])=>pidx(Math.min(p[i],p[j]),Math.max(p[i],p[j]))).sort((a,b)=>a-b).join(",");
 const k=perms.map(key).sort()[0];if(seen.has(k))return;seen.add(k);
 const ans=[];
 for(let p=0;p<1<<m;p++){
 let aN=0,first=-1;
 for(let a=0;a<1<<m;a++){
 let hit=0,solo=0;
 for(let x=0;x<1<<n;x++){
 let s=0;for(let t=0;t<m;t++){const [i,j]=C[t];if(!((x>>i^a>>t)&1)&&!((x>>j^a>>t^p>>t)&1))s|=1<<t;}
 if(!s){hit++;break;}if((s&(s-1))===0)solo|=s;
 }
 if(!hit&&solo===(1<<m)-1){aN++;if(first<0)first=a;}
 }
 if(aN)ans.push([p,aN,first]);
 }
 if(ans.length)out.push({C:C.slice(),ans});
 }
 function ds(i){if(C.length===m){leaf();return;}for(let j=i;j<P.length;j++){C.push(P[j]);ds(j);C.pop();}}
 ds(0);
 }
 return out;
}
const all=[2,3].flatMap(scans);
const got=all.map(x=>[x.C.length,x.ans.length,[...new Set(x.ans.map(y=>y[1]))].join(",")]);
if(JSON.stringify(got)!==JSON.stringify([[2,1,"2"],[3,2,"2"],[4,6,"4"],[5,8,"2"],[6,8,"6"]]))throw Error(JSON.stringify(got));
console.log(all);
```
