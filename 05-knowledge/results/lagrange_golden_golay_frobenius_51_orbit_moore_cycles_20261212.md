# The eleven-cell Golden–Golay clock has 51 Frobenius orbits and twelve induced Moore pentagons

2026-12-12. In the [Golden–Golay syndrome dictionary](ramanujan_golden_golay_paley_syndrome_two_trit_degree_20261212.md), the torus shift acts by x↦θx on F243, where θ has order 11, and Golden–Collatz step 4 on the positions acts by the fourth power of Frobenius F:x↦x³. Use the [Berlekamp–van Lint–Seidel graph](https://www.sciencedirect.com/science/article/pii/B9780121894207500128): x and y are adjacent if their difference is in S={±θ^j:0≤j<11}. This is a graph on syndromes, not the Collatz integer orbit or the secant tournament on fibers.

**The golden step has 51 orbits on the graph, with quotient adjacency spectrum 22¹,4²⁸,(−5)²². Exactly twelve of the 48 five-element orbits are induced C5s.** The other 36 and the three fixed singleton orbits have no internal edges. Six of the C5s use steps ±1 in Frobenius order and six steps ±2. Each is a degree-two Moore graph (diameter two); the whole syndrome graph is not a Moore graph.

## Quotient proof

Every graph automorphism orbit partition is equitable: its adjacency matrix on functions constant on orbits has entries Q_ij equal to the number of neighbors in orbit j of a vertex in orbit i. F has order five, fixes the three elements of F3, and acts freely on the rest, so there are 3+240/5=51 orbits.

For k=1,…,4 the F3-linear map F^k−I has kernel F3 and image the trace-zero subspace (trace invariance and equal dimension four). The trace of θ^j vanishes precisely for j∈{1,3,4,5,9}. This follows by reading the coefficient of degree four in the minimal polynomial X⁵+2X³+X²+2X+2, then applying Frobenius; the complementary five traces are 2 since the sum of all eleven powers is zero and Tr(1)=2. Thus ten elements of S have trace zero. There are 30 x with F^k x adjacent to x, or six orbits. On a free orbit symmetry makes its internal graph circulant on five vertices. If both length types were active it would be K5, impossible because the syndrome graph has only one common neighbor at each edge. Consequently the six orbits for k=1 and the six for k=2 do not overlap, and each is a pentagon. Replacing F by F⁴ gives the same orbits and the same two step types.

The full graph has the standard strongly regular parameters (243,22,1,2). Independently, the perfect radius-two syndrome encoding gives one common neighbor for adjacent vertices (repeat the same error position with opposite sign), and two for nonadjacent vertices (the two orders of the unique pair of signed errors). Hence the eigenvalues are 22,4,−5: on the orthogonal complement of constants adjacency solves A²+A−20I=0. On the 51-orbit subspace the trace is 12·2=24. The multiplicities satisfy f+g=50 and 22+4f−5g=24, giving f=28,g=22.

## What changes when more marks are erased?

The exact quotient census is:

| Allowed symmetry | Orbits | Matrix trace | Multiplicity of 4 | Multiplicity of −5 |
|---|---:|---:|---:|---:|
| F only | 51 | 24 | 28 | 22 |
| F and sign | 26 | 23 | 14 | 11 |
| θ multiplication only | 23 | 20 | 12 | 10 |
| F and θ multiplication (the golden affine action) | 7 | 28 | 4 | 2 |
| F, θ multiplication and sign | 4 | 25 | 2 | 1 |

The adjacency 22 has multiplicity one in each quotient. The marked 7-orbit action is the same orbit classification as the two-trit reader, but the linear adjacency report imposes a different structure. The 23-orbit count is exactly 1+242/11: one zero and 22 multiplicative classes. It echoes [Shannon's second synchronization prime 23](shannon_full_collatz_guarded_cycles_and_two_golay_collision_primes_20261212.md) and the binary Golay length, but does not identify either with these classes. Likewise the older [51-rectangle threshold](hadamard_gilbreath_balanced_rectangle_equality_obstruction_20261212.md) is a numerical echo: those rectangles come from product cuts, not cyclic orbits.

## Exact replay

```js


const U=x=>{let a=[];for(let i=0;i<5;i++,x=Math.floor(x/3))a.push(x%3);return a};
const K=a=>a.slice(0,5).reduceRight((s,x)=>3*s+((x%3+3)%3),0);
const add=(x,y)=>K(U(x).map((a,i)=>a+U(y)[i]));
const neg=x=>K(U(x).map(a=>2*a));
function prod(x,y,p){const a=U(x),b=U(y),z=Array(9).fill(0);for(let i=0;i<5;i++)for(let j=0;j<5;j++)z[i+j]+=a[i]*b[j];for(let i=8;i>=5;i--)for(let j=0;j<5;j++)z[i-5+j]-=(z[i]%3)*p[j];return K(z)}
function pow(x,n,p){let y=1;while(n){if(n&1)y=prod(x,y,p);x=prod(x,x,p);n=n>>1}return y}
const p=[2,2,1,2,0];
if(pow(3,11,p)!==1)throw Error('order');
const tr=x=>[0,1,2,3,4].map(j=>pow(x,3**j,p)).reduce(add,0);
const base=[1,neg(1),add(1,3),neg(add(1,3)),add(1,neg(3)),neg(add(1,neg(3)))];


const H=Array.from({length:11},(_,j)=>pow(3,j,p)),S=[...H,...H.map(neg)];
function quotient(gens){
 const M=Array(243).fill(-1),O=[];
 for(let x=0;x<243;x++)if(M[x]<0){const q=[x];M[x]=O.length;for(let i=0;i<q.length;i++)for(const g of gens){const y=g(q[i]);if(M[y]<0){M[y]=O.length;q.push(y);}}O.push(q);}
 const Q=O.map(q=>{const c=Array(O.length).fill(0);for(const s of S)c[M[add(q[0],s)]]++;for(const x of q){const z=c.slice();for(const s of S)z[M[add(x,s)]]--;if(z.some(Boolean))throw Error("not equitable");}return c;});
 const tr=Q.reduce((a,r,i)=>a+r[i],0),f=(tr-22+5*(O.length-1))/9;
 return {M,O,Q,tr,f,g:O.length-1-f};
}
const F=x=>pow(x,3,p),J=x=>prod(x,3,p);

const expect=[[51,24,28,22],[26,23,14,11],[7,28,4,2],[4,25,2,1],[23,20,12,10]];
const tests=[[F],[F,neg],[F,J],[F,J,neg],[J]];
for(let i=0;i<tests.length;i++){
 const {O,Q,tr,f,g}=quotient(tests[i]);
 if([O.length,tr,f,g].join()!==expect[i].join())throw Error('spectrum');
 if(i===0){
  let d=Q.map((q,j)=>q[j]);if(d.filter(x=>x===2).length!==12||d.some(x=>x!==0&&x!==2))throw Error('orbit types');
  for(const offset of [1,2]){
   const cycles=O.filter(o=>o.length===5&&S.includes(add(pow(o[0],3**offset,p),neg(o[0]))));
   if(cycles.length!==6)throw Error('phase');
  }
 }
}
const traceTable=H.map(tr);
if(traceTable.join()!=="2,0,2,0,0,0,2,2,2,0,2")throw Error('trace');
console.log(expect,traceTable);

```
