# Seven-child, three-phase nonadaptive code

In the one-sign-per-pair model, a comparison can be anchored to the known root phase or to one hidden prime ancestor. Give phase j an edge mask M_j on the children of a linear node; the masks are disjoint. Two states with phase difference δ would have their order comparisons differ by the union of the selected masks. Thus zero-error holds exactly when no nonempty such union is a permutation graph, i.e. an XOR of two linear orders. This is the phase criterion from the ongoing Slack discussion.

## The heptad

Use children 0,…,6 and these three edge-disjoint pentagons:

- A: 3–5–4–1–6–3
- B: 3–0–5–2–4–3
- C: 3–1–0–6–2–3

The unused edges form a hexagon 0–2–1–5–6–4–0. Rotating that rim by two, fixing 3, permutes A,B,C cyclically. Only three masks need checking: A, A+B, A+B+C.

Elementary obstruction: if a graph is the difference of two total orders, orient its edges as in the first order. At the center of any induced two-edge path, both graph edges must point towards the center or both away. Otherwise the endpoints' order would be forced to reverse too. For the following circular lists of edges, each consecutive pair is an induced two-edge path. The number of times their two shared-endpoint incidences differ is odd, so the equality constraints around the list contradict one another. For the last list the two consecutive shared vertices on an edge are allowed to coincide, unlike a usual cycle.

- A: 14,16,36,35,45,14.
- A+B: 05,25,35,36,34,14,45,05.
- A+B+C: 01,05,06,26,24,14,01.

Here is a parity convention to check the certificate without guessing directions. Give each undirected edge ab, a<b, a variable saying whether it points a→b. Adjacent constraints at center v between vu and vw force the XOR of those variables to be [v>u] XOR [v>w]. Sum the constraints over the list. The left side is zero and each displayed list gives 1 on the right.

Three is optimal locally in this model. Each mask needs at least five edges: all graphs with ≤4 edges are permutation graphs. A connected component of such a graph has at most five vertices, and the 120 orders on five vertices suffice for a tiny replay of this claim; concatenate component realizations for a disconnected graph. If four disjoint masks were used on seven children, their union would omit at most one of 21 pairs. Both the complete graph and the complete graph missing one edge are differences of two orders (reverse one order, optionally swap an adjacent pair).

## All sizes m=7^d

Index children by the affine space F_7^d. Each pair belongs to a unique 7-point line. Label each line as above, allocate three distinct ancestor phase bits per line, and use the remaining six comparisons on that line against the fixed root. If two states collide, restrict to any line assigned a differing phase. Its local mask would be the difference of two orders, impossible. Thus the m(m−1)/2 comparison bank can absorb 3 m(m−1)/42=m(m−1)/14 ancestor phase bits, assuming that many suitable ancestors are available. A line decodes independently by testing its eight possible phase patterns for a transitive order. Extra unused phase slots may simply be referenced to the root.

The earlier F_5 affine construction carries one phase per ten pairs; this one carries three per twenty-one pairs. This is a denser zero-extra-query construction, not a global optimum over arbitrary large masks.

## Replay


```js
function orders(n){
 const p=Array.from({length:n},()=>[]);let L=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)p[i][j]=p[j][i]=1<<L++;
 const V=[];function r(a,s,x){if(a.length===n){V.push(x);return}
  for(let i=0;i<n;i++)if(!(s>>i&1)){let y=x;for(let j of a)if(j>i)y|=p[i][j];r([...a,i],s|1<<i,y)}}
 r([],0,0);return [p,V,L];
}
const [q,F,L]=orders(5),R=new Set();
for(let a of F)for(let b of F)R.add(a^b);
for(let i=0;i<(1<<L);i++)if(i.toString(2).replace(/0/g,'').length<=4&&!R.has(i))throw Error('small mask');
const [p,V]=orders(7),M=[460032,45076,18593];
const wanted=new Set();for(let d=1;d<8;d++)wanted.add(M.reduce((x,y,j)=>x^(d>>j&1?y:0),0));
for(let a of V)for(let b of V)if(wanted.has(a^b))throw Error('collision');
for(const [d,w] of [[1,'14 16 36 35 45 14'],[3,'05 25 35 36 34 14 45 05'],[7,'01 05 06 26 24 14 01']]){
 const g=M.reduce((x,y,j)=>x^(d>>j&1?y:0),0);
 const path=w.split(' ').map(s=>[...s].map(Number));let z=0;
 for(let i=0;i+1<path.length;i++){
  const e=path[i],f=path[i+1],v=e.find(x=>f.includes(x)),u=e.find(x=>x!==v),a=f.find(x=>x!==v);
  if(!((g&p[v][u])&&(g&p[v][a]))||(g&p[u][a]))throw Error('not an induced path');
  z^=(v>u)^(v>a);
 }
 if(z!==1)throw Error('not contradictory');
}
console.log('7 nonzero phase masks and all <=4-edge 5-vertex graphs checked');
```
