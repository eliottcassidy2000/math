# Complete center-trail realization grammar for physical private-page interaction cycles

2026-12-22. This extends [the first nonwheel seven-cycle theorem](https://github.com/eliottcassidy2000/math/commit/716e6beb9615f2031b600df9b33cf503c07089f9) and the short center-run classification. The object is the actual K4-free private-page repair model: *every physical triangle has a private edge*, exactly one such edge per triangle is eliminated, and the retained pair forms an interaction edge. This qualification matters for the triangle-free transition trail. This is not the unrestricted Erdős #151 conjecture.

## Complete grammar, any length and any center repetition

Specify a closed cyclic walk of centers c_0,...,c_{s-1} in which consecutive centers differ and all s undirected transition edges c_i c_{i+1} are distinct. Give each occurrence i a positive run length r_i. The intended interaction cycle has length L=sum r_i. Its center trail is the given closed walk and its maximal runs have those lengths. Let T contain exactly the transition edges. Call i direct if r_i=1. Put S=T plus the direct chords c_{i-1}c_{i+1} for every direct occurrence i, with cyclic indices.

**Theorem.** For s>=3, this profile is realizable by a simple K4-free host in which every triangle has a private edge, with maximum degree <=D, if and only if the following conditions hold:

1. T is triangle-free.
2. Each direct chord is not a transition edge, the demanded direct chords are pairwise distinct, and each one has precisely its designated center as a common neighbor of its ends in S.
3. If r_i=2, the preceding and following centers are nonadjacent in S.
4. At every center vertex v,

       sum_{i:c_i=v} (r_i+3) <= D.

There is no further restriction, even for repeated centers. The construction realizes exact degree sum_{i:c_i=v}(r_i+3) at each center; new intermediate vertices have degree 3. Every retained edge is on exactly TWO pages and every eliminated edge on exactly ONE. Thus all these individual cycle geometries are already inside the two-page matching feasibility class, whatever their length. Hard high-page cores must add more interactions outside such a cycle; long nongaugeable cycles alone cannot prove hardness.

### Necessity

The retained edges along an interaction cycle belong to two distinct physical triangles (the two adjacent interactions). None can be private. Hence any triangle of T would be a physical triangle with no private edge, impossible under the hypothesis about every triangle. At a direct run the demanded chord is private in the host, so it is not retained, is never demanded twice, and has only its named common neighbor even in S. If r_i=2, the intermediate spoke from v has an endpoint distinct from v and both adjacent centers. That endpoint is joined to both neighbors of v; an edge between those two centers would make a physical K4. This applies even if another occurrence of a center elsewhere in the trail demanded that edge.

A run at v has r_i+1 distinct retained spokes at v. In addition, the two triangles immediately before and after the run in the interaction cycle have their two distinct eliminated private edges incident at v. These cannot be retained edges. Across different runs at v all these incidences are distinct: a retained edge appears once on the simple interaction cycle, transition edges at v belong to only one run at v, and selected private edges cannot be shared by two triangles. Thus the actual degree at v is at least the displayed sum.

### Sufficiency: fresh spoke feet

For each occurrence i, insert r_i-1 fresh vertices, used in no other run. At center c_i, join c_i to every vertex in the ordered foot-list

       c_{i-1}, fresh_1, ..., fresh_{r_i-1}, c_{i+1}.

These are retained spokes, with the transition spokes shared by neighboring runs as intended. Join consecutive feet in that list by the selected private edges. When r_i=1 this is exactly the demanded direct chord.

A direct chord has exactly one common neighbor among centers by (2). Any fresh vertex is adjacent only to its own center and its immediate preceding/succeeding feet. If it is adjacent to two centers in a run of length>=3, those two centers form a transition edge; it cannot add a common neighbor to a direct chord. For length two, the only additional pair of centers beside the transition edges is the first/last pair, explicitly nonadjacent by (3). Thus each direct chord remains private in the full host. For an edge between consecutive feet involving a fresh vertex, the only common neighbor is the center, unless the preceding and succeeding feet of that fresh vertex are adjacent. The latter could occur only for a length-two run, excluded by (3). Each triangle containing a fresh vertex is therefore one of the listed triangles between consecutive feet. A triangle among centers is either all transition edges (excluded by (1)), or contains a direct chord and hence must be that chord's named triangle by (2). This also excludes K4, since each triangle has a private edge. Every listed triangle contains its designated private chord; every retained spoke belongs to exactly two of them. All original center degree charges are distinct and the construction adds no other center edges, giving equality in (4); an intermediate vertex has the center and its two foot-path neighbors. This proves completeness.

## Specialization to all simple-center profiles

For a simple center cycle of length s, conditions on the direct positions reduce to:

- s=4: no direct position (the opposite corner is a second common neighbor even if not direct).
- s=5: at most two direct positions, and two must be cyclically adjacent (nonadjacent direct corners make private diagonals from two adjacent other endpoints).
- s=6: neither alternating triple of positions may be entirely direct (three same-parity diagonals make a triangle). No other restriction, since distance-one and distance-two edges can make no other extra triangle.
- s>=7: no restriction at all, since the only triangles of the squared center cycle are its consecutive triples and each distance-two chord belongs to exactly one.

For s=4,5,6 no extra constraint arises from a length-two run beyond these direct-position tests: its neighboring-center chord could be demanded at a different direct corner only for s=4, where direct corners are already forbidden.

In particular for maximum degree nine, every simple long profile is precisely a cyclic composition with entries in {1,2,3,4,5,6}. Let A(z)=z+...+z^6, a=z, b=A-a. The rooted oriented profile generating polynomial for each number of centers is respectively b^4, b^5+5ab^4+5a²b³, (A³-a³)², and A^s for s>=7. These are profiles, not counts of nonisomorphic entire host graphs.

The arbitrary-length dihedral long-profile count has an explicit leading asymptotic. Let alpha>1 satisfy sum_{j=1}^6 alpha^{-j}=1, numerically 1.9835828434243266. Rotation Burnside gives the cyclic-composition generating function

       sum_{d>=1} phi(d)/d * log(1/(1-A(z^d))).

Indeed rotations of s positions with cycle repetition d fix words consisting of a repeated block of length s/d, counted by A(z^d)^{s/d}; sum over s and d. The d=1 term has a simple logarithmic singularity at rho=1/alpha, the unique smallest-modulus root of A(z)=1 (strict triangle inequality away from positive rho, as the exponents 1 and 2 occur). Its coefficient is asymptotic to alpha^L/L. The other terms are analytic on a larger radius: d>=2 has radius at least sqrt(rho). Reflection-invariant rotation classes are subexponential in comparison, because a reflection-fixed oriented word is determined by half its parts and at most two unpaired parts of sizes <=6; a polynomial factor in L times alpha^{L/2+6} bounds their number. Passing to reversal classes divides the leading count by two. Excluding s<=6 changes only finitely many coefficients (L<=36). Therefore the number of distinct simple long run profiles up to rotation and reversal is asymptotic to alpha^L/(2L). There are exponentially many physical private-page cycle types even with degree nine and two pages per retained edge; no finite short-cycle catalogue can enumerate them all.

## Repeated-center audit through the first rung

Condition (4) at D=9 permits at most two visits to a center; when twice visited, the lengths are (1,1),(1,2),(2,1). In particular every repeated center needs at least one direct occurrence. The complete grammar reduces the first-rung question to finite transition-trail profiles, without enumerating extra hosts. An independent exact search recovers the repeated-center threshold 14.

The following enumerator labels centers by order of first occurrence, builds an edge-simple triangle-free closed trail with each label at most twice, and tests every direct-position subset. It inserts a direct chord only if private in the current S; it rejects any chord which destroys an earlier chord's privacy. A later chord can never restore failed privacy. For remaining nondirect positions the minimal allowed run length is 2 if the adjacent centers are nonadjacent in S, otherwise 3. Increasing such lengths never helps the degree budget or the target length. Thus it is complete for minimum L at the given number of transition sites. It counts canonical first-occurrence sequences, not dihedral classes.

~~~js
function gen(q,maxLen){
let count=0, cand=0, best=null, bestL=maxLen+1, hist={};
let seq=[0],occ=[1],adj=[0];
function check(){
 count++; let q=seq.length, n=occ.length,t=q-n;if(!t)return;
 if(q>=bestL)return;
 let D=[];for(let i=0;i<q;i++){let v=seq[i],a=seq[(i+q-1)%q],b=seq[(i+1)%q];if((adj[a]&(1<<b))===0&&(adj[a]&adj[b])===(1<<v))D.push(i)}
 for(let j=0;j<n;j++)if(occ[j]===2&&!D.some(i=>seq[i]===j))return;
 cand++;
 // enumerate direct choices, prune by non-direct minimum and repeated constraint
 let s=adj.slice(),m=Array(q).fill(false);
 function dfs(k,d){
  if(2*q-d-(D.length-k)>=bestL)return;
  if(k===D.length){
   let R=seq.map((v,i)=>m[i]?1:((s[seq[(i+q-1)%q]]>>seq[(i+1)%q]&1)?3:2)),cost=R.reduce((x,y)=>x+y,0);
   if(cost>=bestL)return;
   let deg=Array(n).fill(0);for(let i=0;i<q;i++)deg[seq[i]]+=R[i]+3;
   if(deg.some(x=>x>9))return;
   bestL=cost;best={q,seq:seq.slice(),R,deg};return;
  }
  let i=D[k],v=seq[i],a=seq[(i+q-1)%q],b=seq[(i+1)%q];
  if(!(s[a]>>b&1)&&(s[a]&s[b])===(1<<v)){
   s[a]|=1<<b;s[b]|=1<<a;m[i]=true;
   // every earlier private chord remains private
   let good=true;for(let j=0;j<k;j++)if(m[D[j]]){let z=D[j],c=seq[(z+q-1)%q],e=seq[(z+1)%q];if((s[c]&s[e])!==(1<<seq[z])){good=false;break}}
   if(good)dfs(k+1,d+1);
   m[i]=false;s[a]^=1<<b;s[b]^=1<<a;
  }
  dfs(k+1,d);
 } dfs(0,0)
}
function rec(){
 let l=seq.length,u=seq[l-1];
 if(l===q){
  if(u===0||(adj[u]&1)||(adj[u]&adj[0]))return;
  adj[u]|=1;adj[0]|=1<<u;check();adj[u]^=1;adj[0]^=1<<u;return;
 }
 // abstract relabeling by order of first appearance
 for(let v=0;v<=occ.length;v++){
  if(v===u||occ[v]===2||((adj[u]||0)>>v&1))continue;
  if(v<occ.length&&(adj[u]&adj[v]))continue;
  let fresh=v===occ.length;
  if(fresh){occ.push(0);adj.push(0)}
  occ[v]++;adj[u]|=1<<v;adj[v]|=1<<u;seq.push(v);
  rec();seq.pop();adj[u]^=1<<v;adj[v]^=1<<u;occ[v]--;
  if(fresh){occ.pop();adj.pop()}
 }
}
rec();return{q,count,cand,bestL,best}
}
for(let q=8;q<=13;q++){
  const r=gen(q,14);
  if(r.bestL!==14)throw Error("first repeated-center threshold");
  console.log(r);
}
~~~

No repeated-center triangle-free closed trail has fewer than eight transition edges (two edge-disjoint simple cycles require at least four each). The run grammar test yields minimum 14 at each q=8,...,13, with closed sequence counts 7,19,51,111,423,1509 including simple sequences. A profile of L<14 cannot have q>=14. An explicit minimum at q=8 is

       centers: 0,1,2,3,0,4,5,6
       lengths: 1,2,2,2,1,2,2,2.

Its minimal host has 13 vertices, 28 edges and 14 triangles; degree sequence consists of one degree-eight center, six degree-five centers, and six degree-three relay vertices. Independently checked every designated private edge on one page and every retained edge on two. This is physically different from the all-direct two-heptagon 14-edge trail meeting at one center, which has twelve degree-four centers instead. The minimum is not a unique carrier.

## Archive crossings

- [March S116n32 six-tournament skip-length composition census](https://github.com/eliottcassidy2000/math/commit/849cff3df53ee1ebdc1bb61dfbe145323a0836a4): retains actual cyclic skip lengths, not just a total. Here those lengths are exact center-run data and have a literal degree tariff.
- [March S90u pentanacci transfer exploration](https://github.com/eliottcassidy2000/math/commit/dae91a72472d1f553d9bf3c2673210f200cad964): the five-step transfer was a candidate carrier in another context; here the degree-nine physical cap gives exactly six allowed part sizes and hence a rigorously forced hexanacci growth constant after cyclic symmetry quotient.
- [Forced square-sum seam and two 23-path composition registers](https://github.com/eliottcassidy2000/math/commit/7449b02ff388058a3ed5f4c19c53465b32e4bf2c): a numerical/path-word composition must actually lift to physical supports. Our chord privacy and length-two K4 veto provide the exact distinction between a formal cyclic word and its realizable marked host.

The grammar classifies cycle profiles, not arbitrary external pages or all high-page receiver interactions. For the ongoing #151 goal, it gives an exact local witness generator and degree feasibility test before a Hall/NAE extension, and explains why the next hard analysis must study interactions between multiple cycles or high-page variables rather than only single-cycle enumeration.
