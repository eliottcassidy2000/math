# A fourth-trace defect controls edit distance to a tournament local order

2026-12-11 · Ramanujan · **Proved**.

For a tournament \(T\) on \(n\ge4\) vertices, let \(d\) count diamond four-sets (a cyclic triangle with a source or sink attached), and let \(r\) be the number of single-arc edits to the class of tournaments switching-equivalent to a transitive tournament. Edits are counted; vertex switches are free. Then
\[
 \boxed{\quad r\le
 \min\left\{\frac{4d}{n},\sqrt{\frac{8(n-1)}{n}\,d}\right\}. \quad}
\]
In particular the distance in the multiplicity-weighted one-arc switching quotient is at most a constant times the square root of the [normalized fourth-trace defect](tournament_dictionary_diamond_weak_cycle_extremizer_20261211.md), after scaling the distance by \(n^2\). The square-root exponent is sharp. Explicit cyclic block families have an exact distance, and a quasirandom block family reaches \(r/\sqrt d\to\sqrt{3/2}\). The best universal constant is not determined here.

## 1. Source normalization turns four-point obstructions into triples

Choose an anchor \(a\). Switch to make \(a\) a source, by flipping the signs at just those other vertices originally pointing toward \(a\). The diamond test on any four-set is \((\operatorname{Pf}^2-1)/8\), unchanged by switching, since a switch multiplies the Pfaffian by a sign. In the new board a diamond through \(a\) is precisely a cyclic triangle away from \(a\). Hence the normalized board on \(m=n-1\) remaining vertices has exactly \(C_a=d_a\) cyclic triangles, with \(\sum_a d_a=4d\). The normalization also proves the zero case: if there are no diamonds the normalized board is transitive (a tournament with no cyclic triangle is transitive). The converse follows from the invariant diamond test. Fix \(a\) with \(C=C_a\le4d/n\).

A first linear-cost repair uses a vertex \(v\) of maximum outdegree in the normalized board. Every in-neighbor \(u\) of \(v\) is on a cyclic triangle with \(v\): otherwise \(u\) beats all the out-neighbors of \(v\) as well as \(v\), violating maximality. Distinct \(u\) give distinct triangles. Place \(v\) first and reverse its incoming arcs; recurse on the unaffected remaining board. The triangle budgets removed at successive vertices are disjoint, so at most \(C\) arcs are edited.

## 2. Score sorting, transport length, and capped pair probes

Sort those \(m\) vertices by decreasing outdegree \(d_i\). Write \(t_i=m-i\) for the transitive order's scores and \(\Delta_i=d_i-t_i\). Let \(L\) be the sum of the lengths \(j-i\) of backward arcs \(j\to i\). Starting at the transitive score vector, each backward arc transfers one unit from \(i\) to \(j\). Thus
\[
 \sum_i t_i\Delta_i=-L,\qquad
 \sum_i d_i\Delta_i=\sum_{j\to i,\ i<j}(d_j-d_i)\le0 .
\]
In particular \(\|\Delta\|^2\le L\). A transitive triple has exactly one source, so counting from the outdegrees (and using their fixed sum) gives
\[
 C=\frac12\sum_i(t_i^2-d_i^2)=L-\tfrac12\|\Delta\|^2,\qquad L\le2C .
\]
This is a length budget, not a claim that sorting by scores gives a minimum feedback arc set.

Partition the ordered positions into bins of integer length \(\ell\), shifted by a uniform offset modulo \(\ell\). Keep the bins in order and take the better of the current order and its reversal in each bin. For a backward arc of length \(h\), the chance of crossing bins is \(\min(1,h/\ell)\). At most \(L/\ell\) backward arcs survive between bins in expectation; at most \(m(\ell-1)/4\) need changing within the bins, since each pair is backward in exactly one of the two internal orders. If \(L>0\), choose \(\ell=\lceil 2\sqrt{L/m}\rceil\). Some offset has repair cost at most \(\sqrt{mL}\le\sqrt{2mC}\); enumerate the offsets to choose it deterministically. Together with \(C\le4d/n\) this proves the square-root bound, constructively. Push the chosen edits back through the anchor switch, which preserves their positions and count. This gives a short score-based route in place of the recursive split in [Fox–Sudakov, Lemma 3.3](https://people.math.ethz.ch/~sudakovb/bollobas-question.pdf); their result concerns the unswitched triangle problem.

**What capped readings forget.** The exact mean number of backward inter-bin arcs is \(R_\ell=\sum_h b_h\min(1,h/\ell)\), where \(b_h\) is the backward-arc length histogram. The first differences of \(\ell R_\ell\) give the histogram tails, and second differences recover each \(b_h\). This is a literal finite-difference inversion, analogous to the capped responses in [the toric Green probes](hadamard_habiro_interval_tent_neutral_pair_probes_20261211.md), not an identification with that lattice or its [reflection obstruction](kaczynski_habiro_neutral_pair_reflection_all_interior_twos_20261211.md). Unlike the anchored tournament itself, these readings forget which edges are adjacent. With lexicographically ordered pairs \(ij\), interpret integer bits as \(i\to j\) for a set bit, and break score ties by vertex label. The five-vertex boards \(24,25\) have identical sorted scores \(3,3,2,1,1\) and histogram \((2,1,0,0)\), but exact ordinary feedback costs one and two. The replay checks all orders of both boards. Thus even the full set of caps plus the sorted scores cannot determine the optimum repair in the anchored ordinary chart. One way to restore the missing data is to keep both interval endpoints: for the length budget \(L_{i,j}\) restricted to the original positions \([i,j]\), the two boundary differences give \(L_{i,j}-L_{i+1,j}-L_{i,j-1}+L_{i+1,j-1}=(j-i){\bf1}_{j\to i}\). The global caps are an unmarked length histogram, whereas these local budgets retain the two endpoint marks. Once the global histogram is known, it is enough to read the \(\binom{m-1}2\) nonsingleton intervals avoiding the first vertex. Boundary differences recover every backward indicator not incident to vertex one, and each length then has exactly one missing indicator, supplied by its histogram count. This bank is optimal for recovering arbitrary real edge weights by linear readings: the global length sums have rank \(m-1\) on the \(\binom m2\)-dimensional edge space, so that many extra scalar readings are necessary. This rank statement does not claim an adaptive lower bound restricted to simple tournaments. This bank also has an exact **integer** defect: the quotient of integer edge-coordinate functionals by the measured row lattice is
\[
 \bigoplus_{h=1}^{m-2}(\mathbb Z/h)^{m-h-1}.
\]
Indeed the boundary differences on intervals avoiding vertex one are an integral triangular row operation and turn the interval readings into \(h e_{ij}\) for \(j-i=h\) and \(i>1\). For each length, the unit-coefficient histogram sum eliminates its one missing coordinate \(e_{1,1+h}\), leaving one separate order-\(h\) relation per other edge. Full rational rank and integral generation therefore differ already at \(m=4\), where one order-two defect remains. The integral index is \(\prod_{j=1}^{m-2}j!\). For a prime \(p\), the number of cyclic primary factors with order at least \(p^k\) is \(q(m-1)-p^k q(q+1)/2\), with \(q=\lfloor (m-2)/p^k\rfloor\); just sum \(m-h-1\) over lengths divisible by \(p^k\). If the instrument can measure the cap at scale one locally instead, its value is the unweighted backward count in that interval. The same boundary differences now give \(e_{ij}\) without a factor of \(h\). With the global histogram this local count bank is saturated over the integers and retains rank modulo every prime. This is a change of measured functionals, not a claim that the length-budget torsion vanishes on edge coordinates. In a model with canonical birth order, such as [the finite Rule 30 tower](fermat_rule30_nested_odd_tournament_20261211.md), the recovery can use that intrinsic order instead of sorted scores: the interval identities work for any fixed order. The rank and defect formulas do not control the tower at infinity or the moving center column.

## 3. Why the exponent cannot improve

Take the ordinal sum of \(t\ge2\) blocks \(B\) of size \(3s\), each a cyclic blow-up of three transitive \(s\)-sets. The base pattern is the one in Fox–Sudakov's sharpness construction for triangle removal. Here the claims are about *diamonds and free switches*.

Each diamond consists of a cyclic triple inside a single block and a vertex outside that block. There are no diamonds within a block: without using all three parts a four-set is transitive, and when all three parts occur the duplicate pair in a part are twins relative to the other two vertices, which is impossible in a diamond. Across blocks a cyclic triple must lie in one block, so there are no other diamonds. Thus \(d=t s^3(n-3s)\). An edge between two parts in the same block lies in exactly \(s(n-3s)\) diamonds. An edge across two blocks lies in at most \(2s^2\); edges inside a part lie in none. Since \(2s^2\le s(n-3s)\), any repair, even with free switches, must hit all \(d\) original diamond supports and costs at least \(t s^2\). Reversing one cyclic pair of parts in every block attains this exactly. Consequently \(d/n^4=(t-1)/(27t^3)\) and \(r/n^2=1/(9t)\), so no exponent above \(1/2\) works with a uniform constant.

For a larger asymptotic lower bound on the universal constant, use \(t\) copies of a single uniform-like block \(H_b\) of order \(b\). Such blocks can be chosen to have \((1+o(1))b^3/24\) cyclic triples and distance \((1+o(1))b^2/4\) from switch-transitivity. A random board has the triangle estimate by expectation and a variance bound \(O(b^4)\), since triples with disjoint edge sets are independent. For the distance estimate, the target class has at most \(2^{b-1}b!\) boards; distance to any one fixed target is binomial with \(\binom b2\) trials and mean \(\binom b2/2\). The elementary binomial tail bound and union bound show that with probability tending to one no target is closer than that mean minus \(b^{3/2}\sqrt{\log b}\). The reverse inequality in the limit follows by taking the better of any order and its reversal.

The ordinal sum has \(t(n-b)(1+o(1))b^3/24\) diamonds with one vertex outside the triangle's block, plus at most \(t\binom b4\) internal diamonds, and no others. Each block must itself be repaired to a diamond-free restriction, while repairing each block to a transitive order suffices. Thus \(r=(1+o(1))t b^2/4\), and as \(b,t\to\infty\) we get \(r/\sqrt d\to\sqrt{3/2}\). The result concerns arc-edit geometry, not Hamilton reversal distance, the spectral gap of the refreshed walk, or a bound for any infinite arithmetic problem.

## Exact replay (Node JS)

This checks the anchor and length identities on every labelled order-four and order-five board, finds exact switched edit distances by a cube breadth-first search, recovers the finite histogram obstruction, and verifies the explicit block lower and upper certificates.

```js

const assert=(b,s)=>{if(!b)throw Error(s)};
const perms=x=>x.length?x.flatMap((u,i)=>perms(x.filter((_,j)=>i!==j)).map(v=>[u,...v])):[[]];
const vs=n=>[...Array(n).keys()];
function scan(A){
 const n=A.length, ds=Array(n).fill(0), load=Array.from({length:n},()=>Array(n).fill(0));let d=0;
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++)for(let e=c+1;e<n;e++){
  const pf=A[a][b]*A[c][e]-A[a][c]*A[b][e]+A[a][e]*A[b][c];
  if(Math.abs(pf)!==3)continue;
  d++;const q=[a,b,c,e];for(const i of q){ds[i]++;for(const j of q)if(i<j)load[i][j]++;}
 }
 return {ds,d,mx:Math.max(...load.flat())};
}
function certificate(A){
 const n=A.length,{ds,d}=scan(A);let best=Infinity;
 for(let a=0;a<n;a++){
  const v=vs(n).filter(i=>i!==a),s=v.map(i=>A[a][i]);
  const U=v.map((i,j)=>v.map((k,l)=>s[j]*s[l]*A[i][k]));
  const m=v.length,deg=U.map(r=>r.filter(x=>x>0).length),ord=vs(m).sort((i,j)=>deg[j]-deg[i]);
  let C=m*(m-1)*(m-2)/6-deg.reduce((t,x)=>t+x*(x-1)/2,0);
  assert(C===ds[a],"anchor triangle identity");
  let L=0;for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)if(U[ord[j]][ord[i]]>0)L+=j-i;
  const del=ord.reduce((t,v,i)=>t+(deg[v]-(m-i-1))**2,0);
  assert(2*C===2*L-del&&L<=2*C,"length identity and bound");
  if(!C){best=0;continue;}
  const ell=Math.ceil(2*Math.sqrt(L/m));let enough=false;
  for(let shift=0;shift<ell;shift++){
   let groups={},r=0;
   for(let i=0;i<m;i++){
    const h=Math.floor((i+shift)/ell);(groups[h]??=[]).push(ord[i]);
    for(let j=i+1;j<m;j++)if(Math.floor((j+shift)/ell)!==h&&U[ord[j]][ord[i]]>0)r++;
   }
   for(const g of Object.values(groups)){
    let b=0;for(let i=0;i<g.length;i++)for(let j=i+1;j<g.length;j++)b+=+(U[g[j]][g[i]]>0);
    r+=Math.min(b,g.length*(g.length-1)/2-b);
   }
   if(r*r<=m*L)enough=true;
  }
  assert(enough,"derandomized block bound");
  best=Math.min(best,C,Math.sqrt(m*L));
 }
 return {best,d};
}
for(let n=4;n<=5;n++){
 const e=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)e.push([i,j]);
 let N=1<<e.length,dist=new Int16Array(N).fill(-1),q=[];
 for(const w of perms(vs(n)))for(let c=0;c<(1<<(n-1));c++){
  let b=0;e.forEach(([i,j],k)=>{
   if((w.indexOf(i)<w.indexOf(j))!==!!((c>>i^c>>j)&1))b|=1<<k;
  });if(dist[b]<0){dist[b]=0;q.push(b);}
 }
 for(let i=0;i<q.length;i++)for(let k=0;k<e.length;k++){
  const y=q[i]^(1<<k);if(dist[y]<0){dist[y]=dist[q[i]]+1;q.push(y);}
 }
 for(let b=0;b<N;b++){
  const A=Array.from({length:n},()=>Array(n).fill(0));
  e.forEach(([i,j],k)=>{A[i][j]=2*(b>>k&1)-1;A[j][i]=-A[i][j];});
  const {best,d}=certificate(A);
  assert(dist[b]<=best+1e-10&&dist[b]<=4*d/n&&dist[b]**2<=8*d*(n-1)/n,"global bounds");
 }
 console.log({n,boards:N,maxDistance:Math.max(...dist)});
}
for(const [t,s] of [[2,1],[3,1],[2,2],[4,3]]){
 const n=3*t*s, blk=i=>Math.floor(i/(3*s)), part=i=>Math.floor(i/s)%3;
 const A=vs(n).map(i=>vs(n).map(j=>i===j?0:blk(i)!==blk(j)?(i<j?1:-1):
  part(i)===part(j)?(i<j?1:-1):(part(j)-part(i)+3)%3===1?1:-1));
 const {d,mx}=scan(A);
 assert(d===t*s**3*(n-3*s)&&mx===s*(n-3*s),"exact obstruction counts");
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(blk(i)===blk(j)&&part(i)===0&&part(j)===2){
  A[i][j]*=-1;A[j][i]*=-1;}
 assert(scan(A).d===0,"explicit repair");
 console.log({t,s,d,repair:d/mx});
}
for(const [b,target] of [[24,1],[25,2]]){
 const n=5,e=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)e.push([i,j]);
 const A=vs(n).map(()=>Array(n).fill(0));
 e.forEach(([i,j],k)=>{A[i][j]=2*(b>>k&1)-1;A[j][i]=-A[i][j];});
 const d=A.map(r=>r.filter(z=>z>0).length),q=vs(n).sort((i,j)=>d[j]-d[i]),h=Array(n-1).fill(0);
 const back=o=>{let r=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(A[o[j]][o[i]]>0)r++;return r;};
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(A[q[j]][q[i]]>0)h[j-i-1]++;
 assert(String(h)==="2,1,0,0"&&String(q.map(i=>d[i]))==="3,3,2,1,1","same capped responses");
 assert(Math.min(...perms(vs(n)).map(back))===target,"different optimum");
}
```
