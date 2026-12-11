# Tetrahedral pair seams on a graph: exact noiseless costs, sharp noisy contrast

**Proved for the restricted distinct-factor, full-support row model.** This generalizes [Heraclitus's saturated cycle](heraclitus_cyclic_factor_join_parity_optimal_quadratic_reads_20261211.md), following [Ramanujan's join-tree question](ramanujan_triangle_tetrahedron_factor_join_carry_20261211.md). The noisy contrast below also uses the cut language of Euler's raw versus grouped probes. This is a transport and observation model for the four-slot analogy, not a new definition of the archived operations.

## Graph of complementary palettes

Take a connected simple graph G with an edge and one variable x_e per edge. At each vertex v put a block of k distinct normalized linear factors, each supported on all variables of edges incident to v. Assume the factors are distinct over all vertices, as in the predecessor notes. At an edge e=uv the variable simplex on 2k factors is exactly the union of the two endpoint blocks. For k=2 these are tetrahedra. Restrict to the row model in which each variable belongs to precisely one linear factor in each row. The total product then determines a puzzle: rainbow-color each simplex and quotient by a common color permutation.

Across every edge the two k-color sets must be complements. An odd cycle is impossible. In a connected bipartite graph with parts A,B these two palettes are forced after an initial choice, and each block has k! independent internal orders. Normalize one reference block on each side, eliminating global color permutations. The fiber size is (k!)^(|A|+|B|−2). Here and below k≥2. A single edge has a singleton fiber.

## Exact quadratic cost, including graphs without perfect matchings

Querying [x_e x_f] of the **sum** of the rows gives at most two relative permutations, one on each side of the bipartition. On a side it compares the endpoint blocks of e and f, or does nothing if they share the same endpoint: a common linear factor has no quadratic term. For generic incidence weights, summands in the dot product list distinct ordered factor pairs, so the scalar identifies these permutations. Formally two different lists give different polynomials in the incidence weights; there are only finitely many lists for this graph and finitely many polynomial equalities to avoid. For k=2 one uniform positive integer specialization works on *every* graph with at least three vertices: the two weights at each incidence are (1,2) on A and (1,3) on B. Distinct vertices have distinct supports in such a connected simple graph, and weights distinguish twins. On A the two dot products are 4,5 and on B they are 6,10. If both sides appear, the four scalar outputs are 10,11,14,15. If just one side appears its output also distinguishes the two matchings.

The exact number of queries is **max(|A|−1, |B|−1)**, even if adaptive and even if G has no perfect matching. For the lower bound, each transcript generates a comparison graph on each side, with at most one edge per query per side. If one side is disconnected, rename the colors on a component not containing its reference block. All answers on the transcript are unchanged (hence also its adaptive query sequence), but the unordered row tuple changes. Constants and linear coefficients are fixed.

For the upper bound, repeatedly contract the endpoints of each known comparison on its own side, retaining the incidence graph of the current blocks and allowing parallel edges. The quotient stays connected and bipartite. If both sides have at least two remaining blocks, it has two edges with disjoint endpoints: a bipartite graph whose edges pairwise intersect is a star. Read the corresponding original variables. One query merges two blocks on each side. Once one side is a singleton, choose two edges with distinct endpoints on the remaining side and continue. Both comparison graphs are now connected. This is a choice of indices in advance, not a search over row tuples. In the four-row case it is equivalently a pair of binary incidence matrices whose ranks increase in tandem until one saturates.

Example with no perfect matching: let both sides have m vertices, hubs a₀,b₀ joined by an edge, and all non-hub vertices attached to the opposite hub. For m≥3 there is no perfect matching. Query e=(aᵢ,b₀) against f=(a₀,bᵢ) for i=1,…,m−1. Both comparison graphs are spanning stars.

## Errors turn the incidence layout into a real constraint

For a fixed bank with the separating weights, its minimum Hamming distance is the smaller of the two comparison-graph minimum cut sizes, ignoring sides with one vertex. Repeated reads count with multiplicity. Indeed, two color assignments that differ on one side assign a relative change permutation to each block. Any edge across a cut of equal-change classes produces a different response. Conversely, apply one common nonidentity permutation on one side of a minimum cut only. This realizes that cut as the exact changed-report support. Even without separating weights the singleton-flip bounds below hold.

Compare two balanced supports with |A|=|B|=m≥2 and required report distance d, so e erasures and t corruptions are correctable if d≥e+2t+1.

- **Even ring C_(2m), d even:** exactly md/2 reports. The minimum-degree bound on either comparison graph gives the lower bound. Choose the m bag variables of an alternating perfect matching. Query consecutive matching edges in a circular list, taking d/2 copies of the list of reports. Both projected graphs are cycles (parallel edges for m=2).
- **Double star above, every d≥1:** exactly (m−1)d reports. Sum the singleton degree requirements over all 2m−2 non-hub vertices. A read compares at most two non-hub vertices in total, because each of its two input variables is an edge of the double star and has at most one non-hub endpoint. This gives (m−1)d. Repeating each paired spoke query d times attains it.

Thus equal palette dimensions and equal noiseless costs do not determine the noisy budget. At one erasure the ring needs m and the double star needs 2m−2. The mechanism is not a lack of distinct scalar outputs: the very same weights work on both. Euler's repeated two-row P/Q fiber has a different, single-register all-equal read. The present cost is for **raw degree-two** reports.

## Pure gluing versus mixtures

On every bipartite support each complete row belongs to a single palette. The full row sum therefore has the form S_A(σ)+S_B(τ), for the two independent internal-order registers. It can never see correlations between them. For |A|,|B|≥2, take two distinct orders on each side and compare the half-half mixture on the opposite corners (σ₀,τ₀),(σ₁,τ₁) with the other diagonal (σ₀,τ₁),(σ₁,τ₀). Their known products and full mean sums agree identically, for **all** weights. Pure gluing is still decodable at the weights above. [Lagrange's ring computation](lagrange_cyclic_tetrahedral_factor_joins_two_phase_sectors_20261211.md) further proves the generic rank on that support. No claim of recovery of both marginals for arbitrary G is needed here.

The next question is a simultaneous augmentation problem: how many report edges do the two comparison graphs need to reach prescribed edge connectivity when a read must use two incidences of G? The ring and the double star are exact, nearly factor-two separated benchmarks. The binary incidence projection forgets the original coupling; retaining which two projections are produced by the *same* raw coefficient is essential.

## Exact replay

For k=2 the script below checks 40,291 connected labeled bipartite supports (both parts of size at most four, excluding the trivial one-edge case), 2,444,880 root-normalized row assignments, and includes nine balanced supports on 3+3 vertices with five edges and no perfect matching. A separate ring check through order 14 finds 5,460 pure fiber points, 21,816 exact distance comparisons for d=2,4,6,8, 42 adjacent-read deletions and a 64-coefficient exact mixture identity.

```js
function optimalBank(a,b,E) {
 const pa=Array.from({length:a},(_,i)=>i),pb=Array.from({length:b},(_,i)=>i);
 const root=(p,i)=>p[i]===i?i:root(p,p[i]);
 let A=a,B=b, q=[];
 while(A>1||B>1){
  let found=false;
  out: for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++){
   const x=root(pa,E[i][0]), y=root(pa,E[j][0]), u=root(pb,E[i][1]),v=root(pb,E[j][1]);
   if((A>1&&x===y)||(B>1&&u===v))continue;
   if(x!==y){pa[y]=x;A--;}if(u!==v){pb[v]=u;B--;}
   q.push([i,j]);found=true;break out;
  }
  if(!found)throw Error('quotient contraction blocked');
 } return q;
}
const weights=(side,t)=>t===0?1:side?3:2;
function quadGraph(E,bits,a,i,j){
 let s=0;for(let side=0;side<2;side++){
  const u=E[i][side],v=E[j][side];if(u===v)continue;
  const offset=side?a:0,d=((bits>>(u+offset))^(bits>>(v+offset)))&1;
  for(let t=0;t<2;t++)s+=weights(side,t)*weights(side,t^d);
 }return s;
}
let graphs=0, points=0, strict=0;
for(let a=1;a<=4;a++)for(let b=1;b<=4;b++){
 if(a+b<3)continue;
 for(let S=1;S<(1<<(a*b));S++){
  const E=[];for(let i=0;i<a;i++)for(let j=0;j<b;j++)if((S>>(i*b+j))&1)E.push([i,j]);
  const seen=new Set([0]);let size;do {
   size=seen.size; for(const [u,v] of E)if(seen.has(u)||seen.has(a+v)){seen.add(u);seen.add(a+v);}
  }while(size!==seen.size);
  if(size<a+b)continue;
  const bank=optimalBank(a,b,E), sig=new Set();
  if(bank.length!==Math.max(a-1,b-1))throw Error('not at the lower bound');
  for(let z=0;z<(1<<(a+b));z++)if(!(z&1)&&!(z&(1<<a))){
   sig.add(bank.map(([i,j])=>quadGraph(E,z,a,i,j)).join(','));
   points++;
  }
  if(sig.size!==1<<(a+b-2))throw Error('signature collision');
  graphs++;
  if(a===b&&a===3&&bank.length===2&&E.length===5){
   // A missing perfect matching (two left leaves with the same neighbor).
   let match=0;for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++)for(let k=j+1;k<E.length;k++)
    if([0,1].every(s=>new Set([E[i][s],E[j][s],E[k][s]]).size===3))match++;
   if(!match)strict++;
  }
 }
}
console.log({graphs,points,strict});
```

```js
const assert=(ok,msg)=>{if(!ok)throw Error(msg)};
const pairs=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
function colorings(n){
 const out=[], a=Array(n); a[0]=[0,1];a[1]=[2,3];
 function walk(i) {
  if(i===n){if(new Set([...a[n-1],...a[0]]).size===4)out.push(a.map(x=>[...x]));return;}
  for(const p of pairs) if(p.every(x=>!a[i-1].includes(x))) {
   a[i]=p;walk(i+1);a[i]=[p[1],p[0]];walk(i+1);
  }
 } walk(2);return out;
}
const edge=(n,e)=>[e,(e+1)%n];
const w=(v,t)=>t===0?1:v%2===0?2:3;
function quad(a,e,f){
 let q=0; for(const v of edge(a.length,e)) for(const u of edge(a.length,f)) if(v!==u)
  for(let s=0;s<2;s++)for(let t=0;t<2;t++)if(a[v][s]===a[u][t])q+=w(v,s)*w(u,t);
 return q;
}
function sumPoly(a){
 const n=a.length,P=Array(1<<n).fill(0);
 for(let c=0;c<4;c++){
  let r=Array(1<<n).fill(0);r[0]=1;
  for(let v=0;v<n;v++){
   const t=a[v].indexOf(c);if(t<0) continue;
   const next=[...r];for(const e of [v,(v+n-1)%n])
    for(let S=0;S<r.length;S++)if((S&(1<<e))===0)next[S|1<<e]+=w(v,t)*r[S];
   r=next;
  }
  r.forEach((x,S)=>P[S]+=x);
 }return P;
}
let total=0, distances=0, adjacent=0;
for(let n=3;n<=14;n++){
 const C=colorings(n);
 if(n%2){assert(!C.length,'odd cycle has a coloring');continue;}
 const m=n/2, match=Array.from({length:m},(_,i)=>2*i);
 assert(C.length===2**(n-2),'fiber cardinality');total+=C.length;
 const sig=(a,bank)=>bank.map(([e,f])=>quad(a,e,f)).join(',');
 const star=match.slice(1).map(e=>[0,e]);
 assert(new Set(C.map(a=>sig(a,star))).size===C.length, 'star decode');
 const local=Array.from({length:n-2},(_,e)=>[e,e+1]);
 assert(new Set(C.map(a=>sig(a,local))).size===C.length, 'local decode');
 for(let omitted=0;omitted<local.length;omitted++){
  assert(new Set(C.map(a=>sig(a,local.filter((_,j)=>j!==omitted)))).size===C.length/2,'local deletion');
  adjacent++;
 }
 for(const d of [2,4,6,8]){
  const ring=match.flatMap((e,i)=>Array.from({length:d/2},()=>[e,match[(i+1)%m]]));
  const base=sig(C[0],ring).split(','); let min=Infinity;
  for(const a of C.slice(1)) {
   min=Math.min(min,sig(a,ring).split(',').reduce((acc,x,i)=>acc+(x!==base[i]),0));
   distances++;
  }
  assert(min===d,'ring distance');
 }
}
const a=colorings(6)[0],flip=(b,v)=>b.map((p,i)=>i===v?[p[1],p[0]]:p);
const [P,Q,R,S]=[a,flip(a,2),flip(a,3),flip(flip(a,2),3)].map(sumPoly);
assert(P.every((x,i)=>x+S[i]===Q[i]+R[i]), 'mixtures differ');
assert(new Set([P,Q,R,S].map(x=>x.join(','))).size===4,'pure sums collide');
console.log({fiberPoints:total,distanceComparisons:distances,adjacentDeletions:adjacent,mixtureCoefficients:P.length});
```
