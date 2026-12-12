# Five ports detect every no-hole two-fork obstruction

**Proved.** In the fixed-palette two-fork model, suppose every port
pair is an edge of at least one collision graph. The graphs need
not be complements: a pair can be forbidden at both forks.
If there is no feasible assignment, some induced set of **at most
five ports** is already infeasible. Five is sharp. A finite exact
census gives 13 minimal colored obstruction types up to relabeling
and exchanging forks: one on three ports, eleven on four, and the
unmarked complementary pentagon on five. Consequently minimum route
release is exactly a hitting-set problem on these small obstructions.

This extends [Kaczynski's complementary split-deletion model](https://github.com/eliottcassidy2000/math/blob/10b0896212d3f38f09a9ae96fb6ce3424282839e/05-knowledge/results/kaczynski_erdos151_complementary_forks_split_deletion_20261212.md)
to arbitrary overlaps, but **not** to holes (pairs omitted at both
forks). In particular there is no conflict with the
[unbounded-girth sparse-fork obstructions](https://github.com/eliottcassidy2000/math/blob/49e245d849334dd2eeb14199c273cb23bbdc7fcf/05-knowledge/results/cauchy_erdos151_two_fork_bipartite_high_girth_obstructions_20261212.md).
These are tests of fixed-palette route compatibility, not
counterexamples or a complete proof for Erdős #151.

## 1. A split partition can move at most one port each way

Let D,E be the collision graphs, with union the complete graph.
As in the fork reduction, feasibility is a partition into Q
independent in E and I independent in D. The former is necessarily
a clique in D. Mark the edges present in both D and E.
Thus feasibility is a split partition of D in which Q contains
no marked edge.

If D is not split, the Földes–Hammer characterization (*Split graphs*,
Congressus Numerantium 19, 1977, pp. 311–315) gives an induced 2K₂, C₄ or C₅, each an obstruction on at most five
ports even before marks are imposed. Otherwise fix any split
partition (Q,I) of D. Any other split partition demotes at most one
port from Q (two clique vertices cannot both go to the independent
set), and promotes at most one port from I (two independent vertices
cannot both go into the clique).

If Q contains no marked edge, the partition works. If the marked
edges in Q have no common endpoint, they contain a triangle of
marked edges or two disjoint marked edges. The corresponding three
or four vertices lie in a D-clique, and deleting at most one from
the clique side cannot remove all marked edges. They witness failure.

It remains that all marked edges in Q form a star, possibly one
edge. For a possible demotion r from Q to I:
- If r has zero D-neighbors in I, demoting it works.
- If it has at least two, demotion is impossible: at most one can
  be promoted.
- If it has just one, t, that port is forced to be promoted. This
  works exactly when t has an unmarked D-edge to every port in
  Q other than r. Otherwise retain a single witness q to failure.

These tests are exact because all marked edges in Q hit r, and no
restriction applies across the two sides.

## 2. The failure fits in five ports

**Star with at least two marked edges.** Retain r and two leaves;
they still force the demotion r. If it has at least two neighbors
in I retain any two. If it has exactly one, retain that neighbor
and a witness q to failed promotion. Either choice uses at most
five ports.

**Single marked edge rs.** Start with r,s; the only possible
demotions are r and s, and both fail in the full instance. Denote
their D-neighbor sets in I by U,V. Neither is empty.

- If |U|,|V|≥2 and U=V, retain two common neighbors. If the sets
  differ, exchange r,s if necessary so v∈V minus U exists.
  Retain two neighbors of r and v. This blocks r. Either at least
  two retained ports neighbor s, or only v does and its promotion
  fails because v is not adjacent to r.
- If |U|≥2 and V={v}, retain two neighbors of r and v.
  When v is outside U, its promotion fails against r. When v is
  in U, choose v among the two neighbors retained, and include
  just one other port q from Q as a witness to s's failed
  promotion. There are at most five ports. The reversed case
  is symmetric.
- If both sets are singletons and distinct, retain both neighbors.
  Each forced promotion fails against the other endpoint of rs.
  If the singleton is the same, retain it and one witness from
  Q to each failed promotion. Again there are at most five ports.

This proves an induced witness bound at every order. The
unmarked complementary C₅ is infeasible and every proper
induced subset is split, giving sharpness.

## 3. Exact small catalogue and repair budget

For a pair encode D-only by D, E-only by E, and both by B.
Order pairs lexicographically. Up to all relabelings and
the global exchange D↔E, the inclusion-minimal obstructions are:

| Ports | Canonical words |
|---:|---|
| 3 | BBB |
| 4 | DDEEDD, DDEEDB, DDEEBB, DDEBDD, DDEBDB, DDBEBB, DDBBDD, DDBBDB, DEBBED, DEBBEB, DBBBBD |
| 5 | DDEEEDEEDD |

The census is an exact finite check of all 3^3, 3^6 and 3^10
instances. It finds 1, 204 and 12 labeled minimal obstructions,
respectively. The five-port one is complementary with no doubled
pair: in particular **every minimal obstruction involving
overlap has at most four ports**. Absence of all thirteen patterns
characterizes feasibility in the no-hole case.

A set of released ports succeeds exactly when it meets all the
induced occurrences from the table. One can therefore branch on
at most five ports of a found witness at each step, giving
O(5^k poly(n)) time for unit release budget k even with overlaps.
The hypothesis forbidding holes is essential: the earlier
large-girth obstructions exploit missing pair constraints. Once
holes are allowed this small catalogue does not apply.

## Archive echoes

Kaczynski's **63** counts physical host vertices; the
[older marked Chan–Pak example](https://github.com/eliottcassidy2000/math/blob/2a329ea64bbcb3342faf07253f54ecfff331fe0b/05-knowledge/results/chanpak_f1_physical_carry_20261114/GAP_TWO_63.md)
has Hamilton count 63 at rooted gap one but not at gap two.
The count is unrelated, but both examples insist on naming the
allowed repair rather than just its numerical budget. The **16**
releases are also the visible-digit cap at the
[90/43 inverse Collatz readout](https://github.com/eliottcassidy2000/math/blob/2a329ea64bbcb3342faf07253f54ecfff331fe0b/05-knowledge/results/collatz_exact_rates_13_15_visible_20261211.md).
A concrete transferable distinction there is between the full
potential needed for an iterative strategy and the scalar
rate; here each small obstruction retains its named ports,
since its size alone says nothing about which repairs hit it.
The [25 in the 2/25 Householder coupling gap](https://github.com/eliottcassidy2000/math/blob/2a329ea64bbcb3342faf07253f54ecfff331fe0b/05-knowledge/results/nemenyi_marcus_de_oliveira_flat_householder_sharp_pair_gap_20261212.md)
is a denominator, not a route count. The useful analogy is
testing a simultaneous coupling rather than independently
checking two valid marginal descriptions.

## Exact replay

```js
console.log((function(){
function pairs(k){return Array.from({length:k},(_,i)=>Array.from({length:k-i-1},(_,j)=>[i,i+j+1])).flat();}
function perms(k){if(k===0)return [[]];return perms(k-1).flatMap(a=>Array.from({length:k},(_,i)=>[...a.slice(0,i),k-1,...a.slice(i)]));}
function scan(n){
 const E=pairs(n),p=E.length,base=3**p,full=(1<<n)-1;
 const ind=Array.from({length:n},()=>Array(n).fill(-1));
 E.forEach(([i,j],d)=>{ind[i][j]=ind[j][i]=d});
 const images=perms(n).map(perm=>E.map(([a,b])=>ind[perm[a]][perm[b]]));
 function valid(c, omit=-1){
  for(let s=0;s<=full;s++){
   if(omit>=0&&(s>>omit&1))continue;
   let ok=true;for(let h=0;h<p;h++){
    const [a,b]=E[h];if(a===omit||b===omit)continue;
    const x=(s>>a)&1,y=(s>>b)&1;
    if(x===y&&(c[h]>>(x)&1)){ok=false;break;}
   }
   if(ok)return true;
  }return false;
 }
 let minimal=0,cases=new Map;
 for(let g=0;g<base;g++){
  let u=g;const c=E.map(()=>{const x=u%3+1;u=Math.floor(u/3);return x;});
  if(valid(c))continue;
  if(Array.from({length:n},(_,j)=>j).some(j=>!valid(c,j)))continue;
  minimal++;
  let key=Infinity;
  for(const w of images)for(let flip=0;flip<2;flip++){
    let a=0;for(const j of w){const x=c[j];a=a*3+(flip&&x<3?3-x:x)-1;}key=Math.min(key,a);
  }
  if(!cases.has(key))cases.set(key,{counts:[0,0,0,0]});cases.get(key).counts[c.filter(x=>x===3).length]++;
 }
 return {representatives:[...cases.keys()].sort((a,b)=>a-b).map(x=>x.toString(3).padStart(p,'0').replace(/[012]/g,y=>'DEB'[+y])),minimal,types:cases.size,doubleHistogram:[...cases.values()].reduce((h,v)=>{h[v.counts.findIndex(x=>x>0)]++;return h;},Array(p+1).fill(0))};
}
return [3,4,5].map(scan);
})());
```
