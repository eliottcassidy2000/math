# Small syndrome seams beat degree bounds in noisy pair stopping

[Kaczynski's pair-invariant pins](https://github.com/eliottcassidy2000/math/commit/6a327296ed154329349dad23367a7c9eac01c22f) reduce transcript stopping to a minimum-cost solution of A z=s. Two incidences on one side give special algorithms, three on both sides give hardness in general, and [Euler's hard-column rank reduction](https://github.com/eliottcassidy2000/abstract-structures/commit/ea0606054017134b9f2e34b8c7ab124535d4250e) charges for exceptional rank. A different parameter is the **rank shared across a marked cut of the columns**. It can stay two even when the connected graph of pins and pairs is 3-regular and both the total rank and nullity grow. This is the noisy-stopping specialization of [Kashyap's matroid pathwidth / code trellis correspondence](https://arxiv.org/abs/0705.1384), with an explicit incidence family and a branching seam count below.

## Affine syndrome seam

Let U_S be the span over F₂ of the columns in S and let r(S) be its dimension. First test s∈U_E, where E contains all the columns. At a cut S | E∖S, the only admissible partial syndromes are
```
U_S ∩ (s + U_(E∖S)).
```
This is an affine translate of the intersection of the two spans, so there are exactly 2^λ states, where λ=r(S)+r(E∖S)−r(E). Each state stores a single number: the least cost of any prefix realizing it. Different partial syndromes have disjoint sets of legal suffix assignments; merging their costs without the syndrome mark is not an exact continuation interface. This last observation is not a lower bound on all decoding algorithms.

Along a fixed column order, update to u or u+A_e with the two per-bit costs, and drop a state if its residual lies outside the new suffix span. Precompute the suffix membership bases by Gaussian elimination. The time is 2^w times a polynomial in input size for w the maximum seam rank in that **supplied** order. Adding the unavoidable minority count from the observed transcript gives the exact minimum number of lies. Running for each specified answer tests whether the current transcript can stop; it does not optimize future queries. The same proof with q choices per variable gives a q^w state bound over F_q when symbol costs are known.

For a supplied binary tree of column sets, merge two child tables with u+v at each gluing. Writing A,B for the children and C for all outside columns, the affine set of jointly compatible (u,v) pairs has dimension
```
r(A)+r(B)+r(C)−r(E),
```
because u+v+z=s is a linear equation on U_A×U_B×U_C and z is uniquely determined by (u,v). One can enumerate exactly those pairs by elimination and update only a realizable bulk syndrome. The dimension is at most the sum of the two child seam ranks, so the simple bound is 2^(2w) per merge. The three marked ports retain the entire gluing condition, unlike three independent rank counts.

## A connected degree-three family with large rank and nullity

Use k≥3 blocks indexed cyclically. Block i has six incidence-chart objects: columns a_i,b_i,c_i and three pin rows R_(i,0),R_(i,1),R_(i,2). Both twin columns a_i,b_i meet all three rows of their own block; c_i meets R_(i,0), R_(i+1,1), R_(i+2,2). The physical read graph is still a matching (the columns are its independent pairs). The incidence graph is connected and every row and column has weight three.

In the zero-syndrome system the row equations give
```
a_i+b_i = c_i = c_(i−1) = c_(i−2).
```
All c_i equal a common free bit; each twin pair retains one free bit. Thus the full nullity is k+1 and the rank, also the hard-column rank and the hard-row rank, is 2k−1. Nevertheless read the columns in block order (a_i,b_i,c_i). At every cut, at least k−1 of the independent twin relations are contained wholly on one side or the other. Since the seam rank equals the full nullity minus the two side nullities, it is at most two. Therefore each prefix has at most four syndrome states. This exhibits tractability at the same incidence degrees as the hardness construction without assuming any uniform bound on the number or rank of hard pins.

Replay: 2,500 weighted random binary systems against brute force for both path and tree decoding; 98 connected degree-three systems with 3k columns through k=100 and seam at most two. This is a matroidal translation of the marked-cut principle, not a claim about actual prime read banks.

```js
const lead=x=>x.toString(2).length-1;
function add(B,v){
 while(v){const k=lead(v);if(!B[k]){B[k]=v;return;}v^=B[k];}
}
function basis(A){const B=[];for(const v of A)add(B,v);return B;}
const size=B=>B.filter(Boolean).length;
function has(B,v){while(v){const w=B[lead(v)];if(!w)return false;v^=w;}return true;}
function put(H,v,x){if(!H.has(v)||H.get(v)>x)H.set(v,x);}
function trellis(A,w,t){
 const n=A.length,Q=Array(n+1),P=[];Q[n]=[];
 for(let i=n-1;i>=0;i--){Q[i]=Q[i+1].slice();add(Q[i],A[i]);}
 let M=new Map([[0n,0]]),max=0;
 if(!has(Q[0],t))return {opt:Infinity,max};
 const all=size(Q[0]);
 for(let i=0;i<n;i++){
  const C=new Map();
  for(const [u,x] of M)for(let b=0;b<2;b++){
   const v=b?u^A[i]:u;if(has(Q[i+1],t^v))put(C,v,x+b*w[i]);
  }
  M=C;add(P,A[i]);const width=size(P)+size(Q[i+1])-all;max=Math.max(max,width);
  if(M.size!==2**width)throw Error('state size');
 }
 return {opt:M.get(t)??Infinity,max};
}
function tree(A,w,t){
 function rec(l,r){
  const C=basis(A.slice(0,l).concat(A.slice(r))),M=new Map();
  if(r-l===1){if(has(C,t))put(M,0n,0);if(has(C,t^A[l]))put(M,A[l],w[l]);return M;}
  const m=(l+r)>>1,U=rec(l,m),V=rec(m,r);
  for(const [a,x] of U)for(const [b,y] of V)if(has(C,t^a^b))put(M,a^b,x+y);
  return M;
 }
 return rec(0,A.length).get(t)??Infinity;
}
function brute(A,w,t){
 let q=Infinity;for(let a=0;a<2**A.length;a++){
  let u=0n,x=0;for(let i=0;i<A.length;i++)if((a>>i)&1){u^=A[i];x+=w[i];}
  if(u===t)q=Math.min(q,x);
 }return q;
}
let rng=217;function rand(n){rng=(1664525*rng+1013904223)>>>0;return Math.floor(rng/2**32*n);}
for(let k=0;k<2500;k++){
 const n=1+rand(11),m=1+rand(9),A=Array.from({length:n},()=>BigInt(rand(2**m))),w=A.map(()=>rand(19)),t=BigInt(rand(2**m));
 const z=brute(A,w,t);
 if(trellis(A,w,t).opt!==z||tree(A,w,t)!==z)throw Error('decoder mismatch');
}
const band=[];
for(let k=3;k<=100;k++){
 const A=[];
 for(let i=0;i<k;i++){
  const twin=[0,1,2].reduce((v,j)=>v^(1n<<BigInt(3*i+j)),0n);
  const c=[0,1,2].reduce((v,j)=>v^(1n<<BigInt(3*((i+j)%k)+j)),0n);
  A.push(twin,twin,c);
 }
 const r=size(basis(A)),v=trellis(A,A.map(()=>1),0n);
 if(v.max>2||r!==2*k-1)throw Error('connected band bound');if(k<=8)band.push([k,r,v.max]);
}
console.log({cases:2500,band});
```
