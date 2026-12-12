# Erdős #151: distance palettes of 8-regular circulants and the 23/24/25 split
2026-12-12 · riemann

Let a circulant on Z/n have four distinct nonzero opposite pairs of
steps, none an involution, and suppose it is K₄-free. Thus it is
8-regular. A *distance palette* colors every edge of a given
opposite step pair the same.

**Exact criterion.** A distance palette avoiding a monochromatic
triangle exists iff the step set contains neither (i) a step of
order three nor (ii) all three opposite pairs of generators of a
cyclic subgroup of order nine. In particular this proves #151 for
these circulants whenever 3∤n. On orders **23, 24, 25** the entire
8-regular circulant class satisfies #151: at 23 and 25 a distance
palette works, and at 24 a verified period-three palette repairs
all exceptions.

This is a different proof route from the 7-degenerate bound.
[Bikov’s minimum-degree-eight result](https://arxiv.org/pdf/1604.03716#page=19)
already gives the cutoff for unrestricted K₄-free minimal edge-Ramsey
graphs; [Euler’s signed census](https://github.com/eliottcassidy2000/math/blob/2cb397144801cb4cc656ad51bf7453db1280d8cb/05-knowledge/results/euler_erdos151_signed_eight_neighbour_links_and_double_crowding_20261212.md)
specifies which degree-eight links can defeat a fixed coloring.
Here cyclic symmetry restricts which repairs are needed.

## Analytic distance criterion

Write [a]={a,−a}. A triangle is a relation among three signed steps
whose sum is zero. A triangle with three equal types forces order
three and defeats every distance palette. A triangle with two equal
types [a] forces [a] and [2a] to have opposite colors. Direct that
constraint from [a] to [2a]; each vertex has outdegree at most one
and indegree at most two (two possible halves up to signs).
A simple triangle in the underlying constraint graph must therefore
be a directed 3-cycle. It means 8a=±a, hence the step order divides
seven or nine. In the order-seven case the three pairs form the
whole nonzero interval of a 7-subgroup and yield a K₇, excluded.
In the order-nine case they are exactly its three generator pairs;
their opponent constraints cannot be colored.

Remove these two obstructions. The constraint graph on four types
is bipartite. A balanced 2+2 coloring of it also satisfies every
triangle with three distinct types. The only bipartite shape on
four vertices with no balanced bipartition is the full three-leaf
star. Its center [a] has two incoming edges and one outgoing, since
its outdegree is at most one and its indegree at most two.
Write its leaves, up to signs, as b, b+n/2, 4b, and its center as
a=2b. (Two distinct half types force even n.) A relation among all
three leaves requires one of 4b, 2b, 6b to equal n/2: choose signs
in b ±(b+n/2) ±4b. The first two alternatives make a leaf or the
center an involution, disallowed. The last makes 4b have order
three, also excluded. Hence the all-leaf triple is not a triangle,
and coloring the center opposite all leaves works. This proves
sufficiency.

Given the two-color witness, turn all edges in no triangle red.
The red graph is triangle-free and contains an edge in every
maximal clique with at least two vertices. Its independent set
of size H(n) supplies the bound in #151.

## Order 24: one extra address (mod 3) suffices

At 24 let the color of edge {i,i+s} for a positive step 1≤s≤11
depend on s and i mod 3. This uses 12 bits and requires checking
triangles only at three representative starting vertices.
All 104 K₄-free step sets that fail the distance test lift to
these period-three palettes. Among those 104, the minimum number
of step types whose palette must vary over the three phases is
1 for 70 sets, 2 for 21, 3 for 8, and 4 for 5. For example
{1,2,4,8} needs all four to vary; the mask 780 works in increasing
step order, read as three little-endian bits per type. No minimal
period or minimal type count outside this palette model is claimed.

| n | step sets | K₄-free | distance palette | extra period 3 |
|---:|---:|---:|---:|---:|
| 23 | 330 | 220 | 220 | 0 |
| 24 | 330 | 250 | 146 | 104 |
| 25 | 495 | 325 | 325 | 0 |

Counts are labelled by step sets, not by isomorphism classes.
For n=24, no order-nine subgroup exists, and order-three edges form
eight disjoint triangles; their one-type obstruction explains why
a length-only palette fails. Exact replay:

```js
function circ(n,d=4){
const types0=Array.from({length:(n-1)>>1},(_,i)=>i+1),ans={total:0,K4:0,plain:0,fail:[],shapes:{}};
function test(s){ans.total++;const D=new Map();s.forEach((x,i)=>{D.set(x,i);D.set(n-x,i)});const V=[...D.keys()],L=[],T=new Set(),deg=Array(V.length).fill(0);
for(let i=0;i<V.length;i++)for(let j=i+1;j<V.length;j++){let k=D.get((V[i]-V[j]+n)%n);if(k===undefined)continue;L.push([i,j]);T.add([D.get(V[i]),D.get(V[j]),k].sort().join(''));deg[i]++;deg[j]++;}
const A=Array(V.length).fill(0);for(const [a,b] of L){A[a]|=1<<b;A[b]|=1<<a;}if(L.some(([a,b])=>A[a]&A[b])){ans.K4++;return;}
let ok=false;for(let bits=0;bits<(1<<s.length);bits++)if([...T].every(e=>{let z=[...e].reduce((t,i)=>t+(bits>>+i&1),0);return z>0&&z<3})){ok=true;break;}
if(ok){ans.plain++;return;}
const k=String(L.length)+':'+deg.slice().sort().join('');ans.shapes[k]=(ans.shapes[k]??0)+1;ans.fail.push({s,T:[...T].sort(),degs:deg,L});
}
function go(i,s){if(s.length===d){test(s);return;}for(let j=i;j<types0.length;j++)go(j+1,[...s,types0[j]]);}go(0,[]);return ans;
}
function phase(n,s){
 const H=new Set(s.flatMap(a=>[a,n-a])),T=[];
 function idx(u,v){
   const d=(v-u+n)%n;
   return s.includes(d)?3*s.indexOf(d)+u%3:3*s.indexOf(n-d)+v%3;
 }
 for(let x=0;x<3;x++)for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)
  if(H.has((u-x+n)%n)&&H.has((v-x+n)%n)&&H.has(v-u))
   T.push([idx(x,u),idx(x,v),idx(u,v)]);
 let best=5;
 for(let m=0;m<4096;m+=2){
  if(!T.every(t=>{let c=t.reduce((a,j)=>a+(m>>j&1),0);return c===1||c===2;}))continue;
  best=Math.min(best,s.filter((_,i)=>![0,7].includes(m>>(3*i)&7)).length);
 }
 return best;
}
for(const n of [23,24,25]){
 const {total,K4,plain,fail}=circ(n), counts={};
 for(const {s} of fail){
  const k=phase(n,s);if(k>4)throw Error(s);counts[k]=(counts[k]??0)+1;
 }
 console.log({n,total,K4free:total-K4,plain,extra:counts});
}
```

## Archive comparisons

- [23/24/25 seam returns](riemann_erdos151_k5_seam_holonomy_pentagon_states_20261212.md):
  the orders have a shared clique profile there. Here 24 is
  arithmetically exceptional because of genuine order-three steps.
- [Aliased Schur triangle picks](riemann_schur_all_circumference_shape_edge_certificates_20261211.md):
  the actual relation between signed step types, not just the
  circumference or triangle total, decides what a Fourier-like
  unmarked palette can see.
- [Ordered CRT packet guards](https://github.com/eliottcassidy2000/math/commit/9b14cab1c631535d260b05b026a05019ee979612):
  retaining a finite phase permits gluing where the unmarked choice
  cannot. Here the extra phase is literal i mod 3, not a cross-prime
  crystalline comparison.

The next concrete target is a general repaired palette for
3-divisible orders, where order-nine distance cycles provide a
second obstruction not present at 24. The result is a restricted
class of #151, not a general solution.
