# Flat finite-difference phases over every prime palette

2026-12-12. [Lagrange's dyadic decoder](https://github.com/eliottcassidy2000/math/commit/6fffbe722db8436f33f663019667a524e9a7a4f2) and the [128-slot Gilbreath count](fermat_gilbreath_flat84_exact_parity_completion_and_circuits_20261212.md) use binary digits. For a prescribed signed finite difference over any field of characteristic p, base-p digits give an exact completion test, the full inventory of minimal conflicts, and an erasure transfer.

## Geometry of the Frobenius stacks

Let F_q have characteristic p, let N=p^m, let S cyclically shift the coordinate index, and let

    C(N,k) = ker (S−1)^k,    0≤k≤N.

This is the one-root special case of the standard [repeated-root cyclic codes](https://www.isiweb.ee.ethz.ch/papers/arch/gcasta-mass-inspec-1991-1.pdf). It consists of all phases satisfying the stated linear recurrence. The two endpoints are the zero code (k=0) and the full coordinate space (k=N).

For 0<k<N write L=N/p and k=aL+b, 0≤a<p, 0≤b<L. For each i=0,…,L−1 use the p-slot stack x_j=w_(i+jL), with j in F_p. Its permitted values are evaluations of a polynomial of degree at most a. The leading **Newton coefficient** d_i is the coefficient of binomial(j,a), equivalently a! times the usual degree-a coefficient. The vector d on the L stacks must lie in C(L,b). In particular if b=0 the degree bound drops to a−1.

For the proof, the Frobenius identity (S−1)^L=S^L−1 makes (S−1)^(aL) the a-th vertical difference. If the full recurrence holds, these outputs lie in C(N,b): because b<L, applying (S−1)^L forces them constant down each stack, and the remaining condition on one layer is C(L,b). Use the Newton basis binomial(j,r), 0≤r<p. Each vertical difference lowers r by one exactly because all factorials involved are invertible; the identity holds also at the wrap j=p−1 by evaluating the polynomial in F_p. The a-th difference is constant down a stack exactly when the original degree is at most a, and that constant is d_i. This proves both directions. Each stack allows a free lower-coefficient coordinates, so inductively dim C(N,k)=aL+b=k.

## Exact completion and repair

Given any scattered observed slots, a stack with at most a reports can always be interpolated for any prescribed d_i. A stack with j≥a+1 reports fixes a unique degree-at-most-a polynomial from its first a+1 reports. Test the remaining reports against it, then pass its Newton coefficient as one observed symbol to the problem C(L,b). The problem is feasible exactly when the local checks and the smaller problem both pass. On any fixed observed mask, local constraints contribute sum_i max(0,j_i−a−1) to their rank; add the constraint rank of the observed child coefficients. This is an elimination order built from Vandermonde interpolation, not a generic N-by-N solver. With p fixed it takes linear field work in N. If there are s observed slots and total rank R, a compatible mask value has exactly q^(k−s+R) completions.

The same decomposition allows soft costs as well. For each possible d_i, minimize the sum of the p symbol costs over the a lower coefficients of that stack, subject to its leading coefficient d_i. Run the same optimization on C(L,b) with the resulting cost table. This is exact because those lower coefficients are independent once d is chosen. Replacing minimum plus addition by sum and product counts weighted completions instead; for fixed palette the cost-table version is also linear in phase length.

## The complete minimal-conflict inventory

Let J_(N,k)(z) count inclusion-minimal inconsistent support types by their cardinality (one count per support on which a parity check can be violated; not one per nonzero scalar multiple or per assignment). Its exact recursion is

    J_(N,0)(z) = Nz,                    J_(N,N)(z) = 0,
    J_(N,k)(z) = L binom(p,a+1) z^(a+1)                    if b=0,
    J_(N,k)(z) = L binom(p,a+2) z^(a+2)
                 + J_(L,b)( binom(p,a+1) z^(a+1) )        if b>0.

For b=0 every stack is a plain degree-at-most-(a−1) interpolation problem. For b>0 the first term is the first possible local contradiction to degree at most a. Any other minimal check uses at most a+1 known slots in each stack; it therefore lifts a minimal check in the child. To pin a child symbol, any a+1 stack positions work, and fewer never do. Every interpolation coefficient of its highest term on those a+1 positions is nonzero, so none of those positions can be dropped. A lifted check contains no smaller local one; a local check cannot contain another lifted check, since C(L,b) with b>0 contains all constant vectors, and therefore has no singleton check. Feasibility of the masks not containing these supports follows from the same interpolation algorithm. This proves the exact count and minimality.

For example:

- p=2, N=128, k=85 gives 32 weight-4, 128 weight-8, and 24,576 weight-16 supports, recovering the flat-row-84 inventory.
- p=3, N=27, k=13 gives 9 weight-3, 81 weight-6, and 2,187 weight-8 supports.
- p=5, N=25, k=13 gives 25 weight-4 and 50,000 weight-12 supports.

## Erasure transfer, with either random or fixed counts

Independently reveal slots with probability θ and let the reported values be independent uniform field elements. Write F_(N,k)(θ) for compatibility probability. On a stack put

    U = sum_(j≤a) binom(p,j) θ^j (1−θ)^(p−j),
    V = sum_(j≥a+1) binom(p,j) θ^j (1−θ)^(p−j) q^(-(j−a−1)).

U is unforced mass; V is forced, locally compatible mass. Its child value is uniform conditional on passing, since a uniform list of a+1 values gives uniform interpolation coefficients. Different stacks are independent. Thus

    F_(N,k)(θ) = (U+V)^L F_(L,b)( V/(U+V) ),
    F_(N,0)(θ) = (1−θ+θ/q)^N,           F_(N,N)(θ) = 1.

An exact-size random observation law follows by taking the desired coefficient in (1+x)^N F_(N,k)(x/(1+x)) and dividing by the corresponding binomial coefficient. This model does not assume random prime phases.

Literal replay uses prime-field Gaussian elimination, checks 1,000 partial words at p=2,3,5,7 and 8,640 exhaustive masks, and checks the analytic erasure formula in 33 small code parameters. Odd-prime cases concern signed finite differences in the specified palette. Absolute differences do not reduce to a signed linear shift in odd characteristic, so the odd-prime theorem does not assert any unfamiliar Gilbreath bound. This is a finite Frobenius-linear construction, not an absolute shtuka.

```js

const ch=(n,k)=>{if(k<0||k>n)return 0;let r=1;for(let i=1;i<=k;i++)r=r*(n+1-i)/i;return r;};
const mod=(x,p)=>(x%p+p)%p;
function inv(x,p){for(let y=1;y<p;y++)if(x*y%p===1)return y;throw Error("inverse");}
function local(p,k,w){
 const N=w.length;if(k===N)return [true,0];if(!k)return [w.every(x=>x<=0),w.filter(x=>x>=0).length];
 const L=N/p,a=Math.floor(k/L),b=k-a*L,D=Array(L).fill(-1);
 let ok=true,R=0;
 for(let i=0;i<L;i++){
  const x=[],y=[];for(let j=0;j<p;j++)if(w[i+j*L]>=0){x.push(j);y.push(w[i+j*L]);}
  if(x.length<=a)continue;
  let d=0,f=1;
  for(let j=1;j<=a;j++)f=mod(f*j,p);
  for(let j=0;j<=a;j++){
   let h=1;for(let v=0;v<=a;v++)if(v!==j)h=mod(h*(x[j]-x[v]),p);
   d=mod(d+y[j]*inv(h,p),p);
  }
  D[i]=mod(d*f,p);
  for(let j=a+1;j<x.length;j++){
   let t=0;
   for(let u=0;u<=a;u++){
    let g=1;for(let v=0;v<=a;v++)if(v!==u)g=mod(g*(x[j]-x[v])*inv(mod(x[u]-x[v],p),p),p);
    t=mod(t+y[u]*g,p);
   }
   if(t!==y[j])ok=false;R++;
  }
 }
 const [ok2,r]=local(p,b,D);return [ok&&ok2,R+r];
}
function gaussian(p,k,w){
 const N=w.length,B=Array(N).fill(null),R=Array(N).fill(0);let rank=0,consistent=true;
 let tap=[1];for(let i=0;i<k;i++){const T=Array(tap.length+1).fill(0);tap.forEach((x,j)=>{T[j]=mod(T[j]-x,p);T[j+1]=mod(T[j+1]+x,p);});tap=T;}
 for(let s=0;s<N;s++){
  const x=Array(N).fill(0);let y=0;
  tap.forEach((t,j)=>{const i=(s+j)%N;if(w[i]>=0)y=mod(y-t*w[i],p);else x[i]=mod(x[i]+t,p);});
  for(let j=0;j<N;j++)if(x[j]){
   if(!B[j]){
    const a=inv(x[j],p);B[j]=x.map(v=>mod(v*a,p));R[j]=mod(y*a,p);rank++;y=0;break;
   }
   const a=x[j];for(let i=j;i<N;i++)x[i]=mod(x[i]-a*B[j][i],p);y=mod(y-a*R[j],p);
  }
  if(y)consistent=false;
 }
 return [consistent,N-k-rank];
}
function circuits(p,N,k){
 const T={};if(N===k)return T;if(k===0)return {1:N};
 const L=N/p,a=Math.floor(k/L),b=k-a*L;
 if(!b)return {[a+1]:L*ch(p,a+1)};
 if(a+2<=p)T[a+2]=L*ch(p,a+2);
 for(const [d,v] of Object.entries(circuits(p,L,b))){
  const e=(a+1)*Number(d);T[e]=(T[e]||0)+v*ch(p,a+1)**Number(d);
 }return T;
}
function compat(p,N,k,theta){
 if(k===N)return 1;if(!k)return (1-theta+theta/p)**N;
 const L=N/p,a=Math.floor(k/L),b=k-a*L;let U=0,V=0;
 for(let j=0;j<=p;j++){
  const w=ch(p,j)*theta**j*(1-theta)**(p-j);
  if(j<=a)U+=w;else V+=w/p**(j-a-1);
 }
 return (U+V)**L*compat(p,L,b,V/(U+V));
}
let seed=14735311,rnd=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>9)%n,random=0,exhaustive=0,law=0;
for(const [p,N,n] of [[2,128,300],[3,81,270],[5,25,260],[7,49,170]]){
 for(let t=0;t<n;t++){
  const k=rnd(N+1),f=rnd(101),w=Array.from({length:N},()=>rnd(100)<f?(t%3?rnd(p):0):-1);
  if(String(local(p,k,w))!==String(gaussian(p,k,w)))throw Error("random mismatch "+JSON.stringify({p,N,k,w}));
  random++;
 }
}
for(const [p,N] of [[2,8],[3,9],[5,5],[7,7]])for(let k=0;k<=N;k++){
 const rv=Array(1<<N),C={}, theta=0.41;let sum=0;
 for(let s=0;s<rv.length;s++){
  const w=Array.from({length:N},(_,i)=>(s>>i&1)?0:-1);const [,r]=gaussian(p,k,w);rv[s]=r;
  if(String(local(p,k,w))!==String([true,r]))throw Error("literal support mismatch");
  let minimal=r>0,m=0;for(let t=s;t;t&=t-1){if(rv[s^(t&-t)])minimal=false;m++;}
  if(minimal)C[m]=(C[m]||0)+1;
  sum+=theta**m*(1-theta)**(N-m)/p**r;exhaustive++;
 }
 if(JSON.stringify(C)!==JSON.stringify(circuits(p,N,k)))throw Error("circuit mismatch");
 if(Math.abs(sum-compat(p,N,k,theta))>1e-11)throw Error("erasure mismatch");law++;
}
console.log({random,exhaustive,law,binary:circuits(2,128,85),ternary:circuits(3,27,13),five:circuits(5,25,13)});

```
