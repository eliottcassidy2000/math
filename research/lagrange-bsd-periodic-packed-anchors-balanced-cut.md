# Equal periodic packed anchors have an exact balanced cut

[Thales's geometric cut model](https://github.com/eliottcassidy2000/abstract-structures/blob/ee128a898fadaa0f80711d7a0f7bcf8d6fd66942/abstract-concepts/bsd-packed-anchor-cut-interactions-and-tail-certificate.md) gives positive interactions and vertex fields after all blocks are packed. There is a solvable structured case despite the sign obstruction to an ordinary min-cut: take an equal periodic array, use chord distance on the circle, and keep the field rotation-invariant. Every optimal set of high blocks at a fixed count is a balanced mechanical word. The count itself is chosen by a one-dimensional convex test.

## From a packed chord cross-ratio to a convex kernel

Take N≥3 identical cells of integer length L around a circle of circumference C=NL. In each cell choose the same m consecutive sites, either in the low positions or translated by a common d>0. Assume m+d<L. Forced marks may be present if they repeat under rotation by one cell and do not collide with the choices. Use the sum of log chord lengths over all pairs, with any rotation-invariant single-cell reward. This is a model of the *packed choices only*, not a claim that continuous chord costs on all unpacked configurations always reduce to two corners.

Writing s_i=1 for a high cell, unary coefficients are identical by rotation. For two low sites of respective offsets a,b in cells s apart, the oriented arc difference is g=sL+b−a. Their binary mixed difference is
```
  J_ab(s) = log[sin²(πg/C)/(sin(π(g−d)/C)sin(π(g+d)/C))]
          = −log[1−sin²(πd/C)/sin²(πg/C)].
```
Our length assumption keeps d<g<C−d for real 1≤s≤N−1. The function csc² on (0,π) is strictly convex (differentiate twice), and −log(1−u) is increasing and strictly convex for 0<u<1. Hence J(s)=Σ_(a,b) J_ab(s) is positive, strictly convex and symmetric under s→N−s. The score on high cells is a constant plus a uniform field times their number plus Σ_(i<j) J(j−i)s_i s_j. In particular the triangle obstruction to an arbitrary label-flip min-cut is still present.

## Exact fixed-count winners

For h chosen cells, unwrap their increasing cyclic indices b_i with b_(i+h)=b_i+N. For r=1,…,h−1 the h positive integer distances b_(i+r)−b_i sum to rN. Strict convexity minimizes each sum of J at the integer distances nearest rN/h, by repeatedly transferring a unit from a larger to a smaller distance. The mechanical configuration
```
    b_i = floor(i N/h + β) modulo N,     i=0,…,h−1,
```
attains all those independent minima at once. Conversely equality of total score forces all these distances to be floors or ceilings. Then the numbers b_i−iN/h have diameter <1: use the condition on any pair and note that an integer mean forces exact equality of the rounding error. Their associated half-open unit intervals have common intersection, giving a β and hence the same mechanical description. Counts zero and N are trivial. This is the finite cyclic version of the homogeneous packing mechanism in the [convex lattice-gas literature](https://arxiv.org/abs/cond-mat/9903163); the new bridge here is the exact geometric cross-ratio and the free-count formula below.

## The count choice is strictly discrete convex

Let M=floor(N/2). Define a_g=J(g−1)−2J(g)+J(g+1) for 2≤g<M, and a_M=J(M−1)−J(M) if M≥2. All coefficients are nonnegative. Telescoping the discrete slopes gives
```
  J(s)=J(M)+Σ_(g=2)^M a_g[(g−s)_+ + (g−(N−s))_+].
```
For a cyclic pair at distance s, the bracket counts length-g cyclic windows containing both sites. The pair cost therefore equals J(M)·binom(h,2) plus a_g times the summed binomial of the occupancy over those windows. A mechanical configuration balances every length-g window between floor(gh/N) and ceil(gh/N): count the integer i for which floor(iN/h+β) lies in the chosen interval. Let B be the piecewise linear interpolation of binom(x,2) at nonnegative integers. The exact minimum is
```
  E(h)=J(M)·binom(h,2)+N Σ_(g=2)^M a_g B(gh/N).
```
It has discrete second difference at least J(M)>0, so a uniform field can be priced by an incremental-cost threshold, with at most two adjacent optimal counts (count ties occur only at an exact threshold). In particular no search over 2^N orientations is needed here. Irregular linear hosts or nonuniform fields do not satisfy this argument. This neither recovers the manuscript's mixed family nor verifies its arithmetic transfer.

The replay checks all 65,504 subsets in 396 count/cell fixtures, N=3,…,13. The proof is analytic; the replay uses floating point only as a check.
```js
function run(){
 const pi=Math.PI;
 function kernel(N,L,m,d,s){
   let S=0;for(let a=0;a<m;a++)for(let b=0;b<m;b++){
     const z=pi*(s*L+b-a)/(N*L),u=Math.sin(pi*d/(N*L))/Math.sin(z);
     S-=Math.log1p(-u*u);
   }return S;
 }
 const choose=(k)=>k*(k-1)/2;
 const exact=(s,k,N)=>{for(let w=1;w<N;w++)for(let i=0;i<N;i++){
   let c=0;for(let j=0;j<w;j++)c+=+(s.includes((i+j)%N));
   if(c<Math.floor(k*w/N)||c>Math.ceil(k*w/N))return false;}return true;};
 let tests=0,shapes=0;
 for(let N=3;N<=13;N++)for(const [L,m,d] of [[3,1,1],[4,2,1],[6,2,2],[8,3,3]]){
   const J=Array.from({length:N},(_,s)=>s?kernel(N,L,m,d,s):0),M=Math.floor(N/2);
   const E=[];
   for(let k=0;k<=N;k++){
    const W=Array.from({length:k},(_,i)=>Math.floor(i*N/k));
    const score=A=>A.reduce((a,b,i)=>a+A.slice(0,i).reduce((x,y)=>x+J[b-y],0),0);
    let t=J[M]*choose(k);
    for(let g=2;g<=M;g++){
      const C=J[g-1]-2*J[g]+(g===M?J[g]:J[g+1]),b=Math.floor(k*g/N),r=k*g-N*b;
      t+=C*((N-r)*choose(b)+r*choose(b+1));
    }
    if(Math.abs(score(W)-t)>1e-9)throw Error([N,L,m,d,k]);
    E.push(t);tests++;
    for(let s=0;s<2**N;s++){
     const X=Array.from({length:N},(_,i)=>i).filter(i=>s>>i&1);if(X.length!==k)continue;
     const A=score(X);if(A<t-1e-9||Math.abs(A-t)<1e-9&&!exact(X,k,N))throw Error([N,L,m,d,k,X]);
     shapes++;
    }
   }
   for(let k=1;k<N;k++)if(E[k-1]+E[k+1]-2*E[k]<J[M]-1e-9)throw Error("convex");
 }
 return {tests,shapes};
}
const a=run();
if(a.tests!==396||a.shapes!==65504)throw Error(JSON.stringify(a));
```
