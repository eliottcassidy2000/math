# Erdős 151: triangle-free-link incidence eleven closes globally

2026-12-23. Extends Euclid's [ten-edge local frontier](https://github.com/eliottcassidy2000/math/commit/24d3563523dd682f83a213edc8ebc08dea278eee)
and Hardy's [global incidence-ten closure](https://github.com/eliottcassidy2000/math/commit/3db7fee989ab43c5f9fadc02c99d9fe9a0f01a9d).
**Theorem:** every finite triangle palette whose links are triangle-free
and have at most eleven edges admits a red/blue pair selector. This is
not unrestricted incidence eleven, nor unrestricted Erdős #151.

## 1. New local finite frontier

As usual a minimal nonselector has no private pair, every nonempty
link has minimum degree two and fails universal extension.
For triangle-free links with exactly 11 edges there are only SIX
new failing connected isomorphism types. Contract degree-two paths
to a multigraph, retaining all lengths in its canonical label.

- 8 vertices; 01 12 23 34 45 56 60 15 17 36 37; 12 failing signings; kernel `0:1:1,0:2:1,0:3:2,1:2:2,1:3:1,2:3:2,2:3:2`; heavy profiles (degree, # heavyweight neighbors) (4,1), (4,1), (3,2), (3,2).
- 9 vertices; 01 12 23 34 45 56 60 36 67 48 78; 6 failing signings; kernel `0:1:1,0:1:4,0:2:1,1:2:2,1:2:3`; heavy profiles (degree, # heavyweight neighbors) (3,2), (3,1), (4,1).
- 9 vertices; 01 12 23 34 45 56 60 37 28 67 68; 6 failing signings; kernel `0:1:1,0:2:2,0:2:3,1:2:2,1:2:3`; heavy profiles (degree, # heavyweight neighbors) (3,1), (3,1), (4,0).
- 8 vertices; 01 12 23 34 45 56 60 14 27 36 57; 24 failing signings; kernel `0:1:1,0:2:1,0:3:1,1:4:1,1:5:1,2:4:1,2:5:2,3:4:2,3:5:1`; heavy profiles (degree, # heavyweight neighbors) (3,2), (3,2), (3,3), (3,3), (3,2), (3,2).
- 9 vertices; 01 12 23 34 45 56 60 67 18 48 78; 6 failing signings; kernel `0:1:1,0:2:1,0:3:2,1:2:3,1:3:2,2:3:2`; heavy profiles (degree, # heavyweight neighbors) (3,1), (3,1), (3,0), (3,2).
- 10 vertices; 01 12 23 34 40 45 56 67 78 59 89; 2 failing signings; kernel `0:0:5,0:1:1,1:1:5`; heavy profiles (degree, # heavyweight neighbors) (3,1), (3,1).

There are no high-high (degree >=4 at both endpoints) link edges in
any of these six, and every degree-four link vertex has at most one
heavy (degree >=3) neighbor. No link vertex has degree >=5.
The preceding four ten-edge types satisfy the same conditions;
triangle-free links with nine edges or fewer always extend.
A disconnected failing 11-edge link would require a failing component
with >=10 edges and a second min-degree-two triangle-free component
with >=4, impossible.

Exact audit: 6,859 distinct labeled adjacency vectors from the rooted
odd-cycle enumeration; 1,182 fail, six kernels by exact branch-label
permutations. The six kernels and sign counts above distinguish the
types, not merely their degree sequences.

## 2. The one-heavy-neighbor refund

Give a codegree-three pair weight 1/3 per occurrence; give a codegree-four
pair in a triangle weight (2+t)/12, where t counts the other heavy pairs
in that triangle. By the local census its t summed over all pages is
at most two (one at either endpoint). Its total price is therefore at
most 10/12=5/6, STRICTLY below one. No actual triangle contains two
codegree-four pairs, since their shared endpoint would then have
adjacent degree-four vertices in its link.

Apply the [signed light-tree elimination](https://github.com/eliottcassidy2000/math/blob/db1bab5cd22acd5fdea92c4738e8cdad084a3630/research/heraclitus-erdos151-exact-light-dual-tree-boundary-elimination.md).
Light pairs have codegree two, so dual components having cycles impose
no boundary restriction; a tree gives one signed NAE clause on its raw
heavy occurrences. A singleton literal all-heavy triangle has total
price 1 (t=2 at its high pair if present). Every larger tree has two
leaf triangles, each with two heavy pairs, at least one of codegree
three. Each leaf therefore contributes at least 1/3+1/4>1/2.
Every nonliteral clause has raw weight strictly exceeding 1.

Delete tautologies, aggregate repeated same-sign names and normalize
rows to unit weight; column capacities remain <=1. Therefore Hall
holds. Every tight subset consists entirely of singleton all-heavy
triangles with only codegree-three names, all three occurrences retained
inside that subset: a normalized long row is strictly discounted,
and every high name has strict global capacity. The original physical
cubic component is isolated and admits a selector by the
[three-page physical theorem](https://github.com/eliottcassidy2000/math/commit/923eb01b051a6207e4af8d2c780da8ad92a0be88).
The strict Hall remainder is colored by the already established
free-variable forest compiler, then invert the light contractions.
This contradicts minimality and proves the theorem.

The argument deliberately does not identify a heavy-heavy link edge
with an actual all-heavy physical triangle: the opposite pair may
be light. Its tariff counts the two named endpoint incidences separately.

## 3. Reproducible exact census

Start with an odd cycle (length 5,7,9,11). Generate any further edges
among current vertices or to a single new vertex. Every connected
nonbipartite triangle-free graph has such an ordering, by spanning-tree
growth after its odd cycle. Reject triangles, prune too many leaves,
deduplicate finished adjacency vectors. For every binary spoke
assignment, cross edges are free signs and same-color edges force the
complementary sign. Enumerate all free submasks; uncovered words are
exact failures. Contract degree-two chains and canonicalize over the
permutations of the remaining branch vertices. A bipartite graph
always extends; min-degree-two connected graph with no branch vertices
is a cycle and always extends.

```js
let m=11; const seen=new Set(),bad=[];
for(let g=5;g<=m;g+=2){
 let E=Array.from({length:g},(_,i)=>[i,(i+1)%g]);
 let adj=Array(m).fill(0),deg=Array(m).fill(0);
 for(const[a,b]of E){adj[a]|=1<<b;adj[b]|=1<<a;deg[a]++;deg[b]++}
 function rec(n,left){
  if(!left){
   if(deg.slice(0,n).some(d=>d<2))return;
   let key=n+":"+adj.slice(0,n).join(",");
   if(seen.has(key))return; seen.add(key);
   let ok=new Uint8Array(1<<m),tot=0;
   for(let x=0;x<(1<<n)&&tot<(1<<m);x++){
    let f=0,mask=0;
    for(let i=0;i<m;i++){
     let[a,b]=E[i],A=x>>a&1,B=x>>b&1;
     if(A!==B)f|=1<<i; else if(!A)mask|=1<<i;
    }
    for(let s=f;;s=(s-1)&f){
     if(!ok[mask|s]){ok[mask|s]=1;tot++}
     if(!s)break;
    }
   }
   if(tot<(1<<m))bad.push({n,E:E.map(e=>e.slice()),count:(1<<m)-tot});
   return;
  }
  if(deg.slice(0,n).filter(d=>d===1).length>2*left)return;
  for(let a=0;a<n;a++)for(let b=a+1;b<=Math.min(n,m-1);b++){
   if((adj[a]>>b&1)||(adj[a]&adj[b]))continue;
   adj[a]|=1<<b;adj[b]|=1<<a;deg[a]++;deg[b]++;E.push([a,b]);
   rec(Math.max(n,b+1),left-1);
   E.pop();deg[a]--;deg[b]--;adj[a]^=1<<b;adj[b]^=1<<a;
  }
 }
 rec(g,m-g);
}
console.log(seen.size,bad.length);
for(const {n,E} of bad){
 const d=Array(n).fill(0);
 for(const [a,b] of E){d[a]++;d[b]++;}
 if(Math.max(...d)>4)throw Error("degree");
 for(const [a,b] of E)if(d[a]>=4&&d[b]>=4)throw Error("two highs");
 for(let a=0;a<n;a++)if(d[a]===4){
  let k=0;
  for(const [u,v] of E)if((u===a&&d[v]>=3)||(v===a&&d[u]>=3))k++;
  if(k>1)throw Error("heavy");
 }
}
```
The shorter direct audit printed 6859,1182 and passed each local condition.
Kernel canonicalization is optional for the global proof; the properties
are tested directly on every one of the 1,182 labeled failures.

## Historical crosswalks

- [THM-264 odd girth and binary support](../01-canon/theorems/THM-264-omega-girth-binary.md):
  small odd support controls exact local obstructions; here the extra
  edge changes the obstruction family without changing its price class.
- [October Pascal boundary price, cited in the endpoint tariff](erdos151-degree-eight-analytic-endpoint-page-tariff.md):
  separate endpoint counters retain the information needed to pay for
  actual heavy companions.
- [Two-guard cubic high-girth census](../05-knowledge/results/kaczynski_two_guard_cubic_core_high_girth_census_20261211.md):
  contracting named two-degree chains preserves the phase data needed
  for a finite high-girth census, not solely the Betti number.

Next: triangle-free incidence twelve, where new high-degree ports may
need broader tariffs. The general incidence-nine problem without the
triangle-free-link condition is separate. 
