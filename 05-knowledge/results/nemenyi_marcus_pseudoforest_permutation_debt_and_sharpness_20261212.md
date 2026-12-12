# Permutation debt and exact equality in branching Marcus blocks

**Proved.** In [Euclid's branching choice model](https://github.com/eliottcassidy2000/math/blob/ed381fb1c0d3917e8a9dad481775ceb7aafeaeed/05-knowledge/results/euclid_marcus_pseudoforest_choice_graph_20261212.md),
suppose the choice pseudoforest is simple, excluding parallel two-edge
cycles. Let p be the probability that independent choices weighted by
squared coefficients do not give a permutation. Let ν be the matching
number of the mutual-option graph. With X the product of the squared
norms of the mixed vectors,

    per(A) ≥ 2^n X (1+p/6),
    per(A)/per(G) ≥ 2^(n−ν) (1+p/6).

The 1/6 in the *physical* bound is sharp. Euclid's base ratio
2^(n−ν) is attained exactly by pure choices forming a permutation
with ν reciprocal pairs. When both graphs are forests there is
an exact finite minimization for the true ratio, even if the two
separate lower bounds cannot be achieved together. One five-block
example has exact factor 12 rather than the matching estimate 8.

The result concerns this restricted family of the
[Marcus block-permanent conjecture](https://conjectures.io/problems/fulloldproblemscatalog-marcusblockpermanent-conjecture).
It is distinct from [Ramanujan's model with choices on an underlying tree](https://github.com/eliottcassidy2000/math/blob/0d390a6e05ccce7c8bc5a877846c06a9a9231112/05-knowledge/results/ramanujan_marcus_tree_sharp_factor_matching_deficiency_20261212.md):
here the choice-graph edge joins a block's two targets, not necessarily
its anchor. The added charge keeps track of whether two separately
possible tests can pass in the same assignment.

## 1. Two graphs, two projections

In each block i use e_i and a nonzero vector w_i on one or two
distinct coordinate options j≠i. The full Gram matrix is A, and
G_ij=per(A_ij). A word f chooses one option from every block. Under the
product probability its mass is the product of squared selected
coefficients divided by X. Write d_j for the number of targets equal
to j. Since Σ d_j=n, f fails to be a permutation exactly when some
d_j≥2. One-option blocks count as fixed loads; zero coefficients can
remove options from the probability space.

As in Euclid's proof, the packet permanent is the squared Fock norm
in undirected anchor-target edge variables. A word's underlying
edge occupation has one cycle in every occupied connected component.
Tree branches are forced towards its cycle; a simple cycle has
at most two orientations, and has two only when all its edges are
mutual. A doubled edge has one orientation and weight two. Bounding
a two-term squared sum by twice the sum of squares, one can charge
each factor of two to a distinct mutual matching edge. This gives
per(G)≤2^ν X, with no pseudoforest assumption on the physical side.

For the physical polynomial (product_i z_i) product_i w_i(z),
the choice graph instead places an edge *between the available
targets* of every two-option block. After removing the known
one-option loads, leaf elimination recovers all branch choices from
the output exponents: on a leaf its incident edge either contributes
one or zero at that leaf, and then the edge can be removed.
Consequently physical fibers for distinct branch choices are
orthogonal. Condition on their choices and compare the remaining
norm to 2^n times the corresponding probability mass. The normalized
weight at an output coordinate of load d is (1+d)!/2^d,
at least one, and at least 3/2 when d≥2.

## 2. Here is where the lost mass goes

Tree components have no ambiguity, so their physical factor is at
least 1+p_local/2. In a unicyclic component, fix the already determined
branch choices. Write l for external load and d for cycle load at a
cycle vertex. Relative to its load-d cycle norm, the added factor is

    e_d(l) = (1+d+l)! / [ 2^l (1+d)! ] ≥ 1.

Let m≥3 be the cycle length. The two constant cycle directions have
the same profile d=1 at every cycle vertex. Their total probability
mass is x, and let r be the geometric mean of their probabilities.
The combined squared coefficient is at least x−2r in units of the
cycle coefficient mass. Write M=1−x for the mixed-word mass.
Complementary mixed words have probability product r², so
M≥(2^m−2)r. Each mixed word has pure cycle weight at least 3/2
because some d=2.

- If some off-cycle coordinate has load ≥2, its factor at least
  3/2 multiplies the base cycle bound ≥1. That base follows from
  x−2r+(3/2)M≥1; the added factors e_d(l) only increase the
  nonnegative norm terms.
- If all off-cycle coordinates have load ≤1 and all l on the cycle
  vanish, only the mixed cycle words cause any collision.
  The normalized physical norm is at least
  x−2r+(3/2)M≥1+M/6.
- Otherwise choose a cycle vertex with l≥1. There is a collision for
  every cycle word, since the total cycle load exceeds m. At the marked
  vertex the constants have e_1(l)≥3/2, so keep at least (3/2)|sum
  of their coefficients|². In a complementary mixed pair the two cycle
  loads add to two. If they are 0 and 2, their weights are at least
  3/2 and 3; if both are 1, their weights are both at least 9/4.
  Relative to 7/6 times their separate probability weights, any such
  pair therefore gains at least r: in the first case apply AM–GM to
  margins 1/3 and 11/6; in the second the two margins are 13/12.
  There are at least three mixed pairs. Their gain pays the possible
  loss 3r in the retained constant contribution, and its positive
  part already has coefficient ≥7/6. Hence the conditioned factor is
  at least 7/6.

Thus every component's conditioned norm dominates one plus a sixth
of its own collision probability. The components factor after the
conditioning, and the product of these bounds is at least one plus
a sixth of the probability of a collision anywhere (the union bound
already suffices). Taking the average over the orthogonal branch
choices proves the claimed physical bound. The triangle choice graph
with equal-magnitude options and opposite phases for the two constant
cycle products attains it: its only collision mass is M=3/4, and its
normalized physical norm is 9/8. This shows sharpness of the
coefficient 1/6 independently of possible slack in the packet bound.

## 3. Exact equality, and when two forests suffice

If the base ratio 2^(n−ν) is attained, the physical estimate forces
p=0. Fix a nonzero choice at every block except one. The remaining
block cannot have two nonzero choices, since changing exactly one
target of a permutation destroys the permutation. Hence all blocks
are pure, forming a permutation. For a pure permutation with D
reciprocal pairs, per(A)=2^n X and per(G)=2^D X. This proves the exact
equality criterion D=ν. In particular if no perfect assignment is
available the ratio improves by at least 7/6 uniformly.

If both the choice graph and mutual graph are forests, neither
projection merges different words: leaf recovery proves physical
injectivity, and the packet proof cannot have a reversible simple
cycle. Therefore the full ratio is a weighted average of the pure ratios
[product_j (1+d_j(f))!]/2^D(f), with nonnegative packet weights. The
sharp universal constant is the minimum over allowed words f, since
a single admissible word can be selected by taking pure mixed vectors. This formula also identifies a case in which a nonpermutation
word is strictly better than every permissible permutation. For
anchors 0,1,2,3,4 take target lists

    (4,3), (2,3), (4,1), (2), (1,0).

Both graphs are forests and ν=2. The only permutation is
(4,3,1,2,0), with one reciprocal pair, giving 16. Every other word
has physical factorial product at least (3/2)·2^5 and packet
denominator at most four, giving at least 12. The word
(4,2,1,2,0) has loads (1,1,2,0,1) and exactly two reciprocal
pairs, attaining 12. It meets neither the permutation condition nor
the naive bound 2^(5−2)=8.

For clarity, permutations can be enumerated without complex
optimization: in each component, the number of choice edges plus
its fixed-target load must equal its vertex count. A tree then has
exactly one fixed target and all edges point away from it (choosing
the head); a unicyclic component has no fixed target, its branches
point away from the cycle and its cycle has two directions. Count
reciprocal pairs of those assignments to test equality. This says
nothing about the general exact minimum for cyclic choice graphs
when that equality criterion fails.

## Replay

The code checked 2,542 simple pseudoforest instances, including
949 with a simple cycle and 1,593 with both graphs forests. It
groups coefficients by both projections, and checks the quantitative
bound and the exact-forest lower formula before taking any ratios.

```js
console.log((function() {
const Z=[0n,0n], O=[1n,0n];
const add=([a,b],[c,d])=>[a+c,b+d],mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const abs=([a,b])=>a*a+b*b,fac=n=>n<2?1n:BigInt(n)*fac(n-1);
const range=n=>Array.from({length:n},(_,i)=>i);
function graph(P) {
 const n=P.length,mut=P.map((p,i)=>p.filter(j=>P[j].includes(i)));
 const adj=range(n).map(()=>[]),edges=new Set();
 for(const p of P)if(p.length===2){const [i,j]=p,key=[i,j].sort((a,b)=>a-b).join();
  if(edges.has(key))return null;edges.add(key);adj[i].push(j);adj[j].push(i);
 }
 const forest=(G,cycles)=>{const seen=new Set();let total=0;
  for(const i of range(n))if(!seen.has(i)){const B=[i];let twice=0;seen.add(i);
   for(const s of B){twice+=G[s].length;for(const t of G[s])if(!seen.has(t)){seen.add(t);B.push(t);}}
   if(twice>2*(B.length-1+cycles))return null;
   total+=twice/2-B.length+1;
  }return total;
 };
 const cyc=forest(adj,1);if(cyc===null)return null;
 const f=forest(mut,0)!==null&&cyc===0;
 function match(S){if(!S)return 0;const a=S&-S,i=31-Math.clz32(a),T=S^a;
   return Math.max(match(T),...mut[i].filter(j=>T>>j&1).map(j=>1+match(T^(1<<j))));
 }
 return {nu:match((1<<n)-1),f,cyc};
}
const loadmap=(M,key,c)=>M.set(key,add(M.get(key)??Z,c));
const norm=M=>[...M].reduce((s,[k,v])=>s+abs(v)*k.split(',').reduce((x,y)=>x*fac(+y),1n),0n);
let count=0,cycles=0,forests=0,attain=0,noassign=0,cases=[];
function test(P,V,g) {
 const n=P.length,X=V.reduce((p,a)=>p*a.reduce((q,c)=>q+abs(c),0n),1n);
 const E=[...new Set(P.flatMap((p,i)=>p.map(j=>[i,j].sort((x,y)=>x-y).join())))];
 const D=Array(n).fill(1), K=Array(E.length).fill(0), F=new Map(),G=new Map(),target=Array(n).fill(-1);
 let Y=0n,best=null,sharp=false,any=false,bestWord=null;
 function rec(i,k,w) {
  if(i===n){
   loadmap(F,D.join(),k);loadmap(G,K.join(),k);
   const perm=D.every(d=>d===2),d=K.filter(s=>s===2).length;
   if(!perm)Y+=w;else any=true;
   if(perm&&d===g.nu)sharp=true;
   const a=D.reduce((p,s)=>p*fac(s),1n),b=2n**BigInt(d);
   if(!best||a*best[1]<best[0]*b){best=[a,b];bestWord=target.slice();}
   return;
  }
  P[i].forEach((j,t)=>{const e=E.indexOf([i,j].sort((a,b)=>a-b).join());
   K[e]++;D[j]++;target[i]=j;rec(i+1,mul(k,V[i][t]),w*abs(V[i][t]));D[j]--;K[e]--;
  });
 }
 rec(0,O,1n);
 const f=norm(F),p=norm(G),base=2n**BigInt(n),u=2n**BigInt(g.nu);
 if(f*6n<base*(6n*X+Y)||p>u*X)throw Error("quantitative");
 if(g.f&&(f*best[1]<p*best[0]))throw Error("exact forest");
 if(g.f&&!sharp&&cases.length===0&&any)cases.push({P,nu:g.nu,ratio:best.map(String),bestWord});
 if(g.f)forests++;if(g.cyc)cycles++;if(sharp)attain++;if(!any)noassign++;count++;
}
let seed=4910833;
const rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%n;};
for(let k=0;k<4200;k++){
 const n=3+rnd(7),P=range(n).map(i=>{
  const p=range(n).filter(j=>i!==j),a=p.splice(rnd(p.length),1);
  if(rnd(4))a.push(p[rnd(p.length)]);
  return a;});
 const g=graph(P);if(!g)continue;
 const V=P.map(l=>l.map(()=>{const c=[BigInt(rnd(9)-4),BigInt(rnd(9)-4)];return abs(c)?c:O;}));
 test(P,V,g);
}
const tri=[[1,2],[2,0],[0,1]];
test(tri,[[O,[-1n,0n]],[O,O],[O,O]],graph(tri));
return {count,cycles,forests,attain,noassign,cases};
})());
```
