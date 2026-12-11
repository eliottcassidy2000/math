# Exact Frobenius clocks and clean signed windows on higher-order Bose lines

2026-12-11 · weil · full-degree affine Bose charts

The [arbitrary-stride norm test](https://github.com/eliottcassidy2000/math/commit/ea4c3093f76a610fd8755cf86c02481650a7a178) answers whether a full-degree line is fixed at a given stride, not whether that is its *first* stride. The [higher-order construction](https://github.com/eliottcassidy2000/math/commit/bd520beea1685eeed152a3d0a6703d781c12cd68) plants the tower in a $B_m$ set. Here we give exact counts by first stride and extend the [quadratic forced-ancestor and isolation argument](https://github.com/eliottcassidy2000/math/commit/634f5968cd92aa699edadb06f1487ea37828a9ef) to **every extension degree**. The prefix may be clean on both sides of the planted exponent 0, without deleting other marks.

## Exact clocks, not just fixed points

Write $q=p^r$, $m\ge2$, $Q_j=(q^j-1)/(q-1)$. A line $L=1+w\mathbb F_q$ is represented by the direction class $[w]\in\mathbb F_{q^m}^\times/\mathbb F_q^\times$. Define $D$ to be the multiplicative order of the class, and $\lambda=w^{q-1}$; the latter also has order $D$. The degree and first stride are
$$
\left[\mathbb F_q(w):\mathbb F_q\right]=
\min\{j\mid m: D\mid Q_j\},\qquad
f=\operatorname{ord}_D(p)=[\mathbb F_p(\lambda):\mathbb F_p].
$$
The degree test follows by looking at the direction subgroup of order $Q_j$ for each subfield; the clock test follows from Frobenius acting by multiplication by $p$ on direction exponents. Thus the number of full-degree lines with exact clock $f$ is the sum of $\varphi(D)$ over $D\mid Q_m$ of order $\operatorname{ord}_D(p)=f$, excluding those dividing any $Q_{m/\ell}$ for a prime $\ell\mid m$. Equivalently, define $D_f=\gcd(Q_m,p^f-1)$. An exact clock $f$ is realized iff $D_f$ passes both tests: if any divisor does, the fixed subgroup generator of order $D_f$ also does. (A full-degree $D$ cannot equal 1.) For example $q=4,m=3$ has 2, 6 and 12 full-degree lines with exact clocks 2, 3 and 6 respectively, even though only the first of those clocks is minimal over the family.

## A primitive chart contains exactly its phase in a long signed window

Fix a full-degree line with first clock $f$ and a positive dilation $g$. Write $g=p^u g_0$ with $p\nmid g_0$, and let $h$ be primitive in $\mathbb F_{q^m}$ with $h^g\in L$. Then exponent 0 and all the exponents
$$
g_0p^v,\qquad v\ge0,\qquad v\equiv u\pmod f
$$
belong to the chart, ancestors included. Indeed $x\in L$ is equivalent to $x^q=\lambda x+1-\lambda$. Applying Frobenius, or its inverse, shifts the label $\lambda$ by the same Frobenius action, so $h^{g_0p^v}$ has the same label exactly when $v\equiv u\pmod f$. These powers are distinct from 1: $h^g$ is on a nontrivial direction and has the same order as $h^{g_0}$.

For positive $k$ of different prime-to-$p$ part, chart membership forces
$$
(\lambda X^g+1-\lambda)^k-(\lambda X^k+1-\lambda)^g=0
\quad\text{at }X=h.
$$
It is not an identity: since $\lambda,1-\lambda$ are nonzero, the sets of distinct roots of the two sides before subtraction have sizes equal to the prime-to-$p$ parts of $g$ and $k$. Its degree is at most $gk$. For a negative exponent $-k$ with $k>0$, membership forces
$$
(\lambda X^g+1-\lambda)^k(\lambda+(1-\lambda)X^k)^g-X^{gk}=0.
$$
Its constant term is nonzero and its degree is at most $2gk$. Thus the number of bad generators in the signed radius $W$ is at most $3gW(W+1)/2$. Also **every** compatible primitive generator is already clean for $2gW<rm/f$: the polynomial coefficients lie in $\mathbb F_{p^f}$, and a primitive element has degree $rm/f$ over that subfield (the clock divides $rm$).

For the longer existence window, set $N=q^m-1$, $t=\gcd(g,N)$, $M=N/t$. The original [Katz line estimate](https://web.math.princeton.edu/~nmk/old/estcharsums.pdf) bounds each nontrivial multiplicative character sum on $L$ by $(m-1)\sqrt q$, since scaling sends $L$ to a full-degree translate of the base field. Inclusion–exclusion within the order-$M$ multiplicative subgroup gives $q\varphi(M)/N+O((m-1)2^{\omega(M)}\sqrt q)$ elements on $L$ of exact order $M$. Each such element has exactly $\varphi(N)/\varphi(M)\le t$ primitive $g$th roots, by reduction of units modulo $M$. Thus the count of clean primitive generators is bounded below by
$$
q\,\frac{\varphi(N)}N
-t(m-1)2^{\omega(M)}\sqrt q-\frac{3gW(W+1)}2 .
$$
With $m$ fixed this is positive uniformly for $t\le q^{1/2-\epsilon}$ and $gW^2\le q^{1-\epsilon}$ for sufficiently large $q$. In particular, for fixed dilation on any sequence of full-degree lines, every fixed radius $q^\theta$ with $\theta<1/2$ is attainable. The lines need not share one fixed $\lambda$ or clock as $q$ grows. The chart itself gives a cyclic $B_m$ set and its ordinary representatives give size $q$ over length $q^m-1$; this asserts no general Sidon-prefix extension outside the Frobenius phase. 

The replay compares actual direction counts with the order-divisor formula and enumerates all signed-window hits of compatible primitive generators in seven small fields. It checks 16 clock classes and 4,560 generators. E.g. over $q=16$ in degree 3 with dilation 2 and radius 12, each of the exact clocks $2,3,6,12$ has a clean representative; the first clock's signed prefix is exactly $\{0,2,8\}$. Small cases are not claimed to meet the uniform asymptotic threshold.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function field(p,m){
 const N=p**m,R=N-1,m0=(x)=>(x%p+p)%p;
 const digs=(x,k=m)=>Array.from({length:k},(_,i)=>Math.floor(x/p**i)%p);
 const pack=v=>v.reduce((s,t,i)=>s+m0(t)*p**i,0);
 const add=(x,y)=>pack(digs(x).map((t,i)=>t+digs(y)[i]));
 const sub=(x,y)=>pack(digs(x).map((t,i)=>t-digs(y)[i]));
 for(let f=1;f<N;f++)if(f%p){
  const F=digs(f);
  function times(x,y){const X=digs(x),Y=digs(y),C=Array(2*m-1).fill(0);
   for(let i=0;i<m;i++)for(let j=0;j<m;j++)C[i+j]+=X[i]*Y[j];
   for(let i=2*m-2;i>=m;i--)for(let j=0;j<m;j++)C[i-m+j]-=m0(C[i])*F[j];
   return pack(C.slice(0,m));
  }
  const g=p,powers=[1],seen=new Set([1]);let z=1;
  for(let i=1;i<R;i++){z=times(z,g);if(z===0||seen.has(z))break;seen.add(z);powers.push(z);}
  if(powers.length!==R||times(z,g)!==1)continue;
  const log=new Int32Array(N).fill(-1);powers.forEach((u,i)=>log[u]=i);
  const pow=(x,e)=>x===0?0:powers[(log[x]*e)%R];
  return {N,R,powers,pow,add,sub,times,log};
 }throw Error("field");
}
function ord(p,d){let k=1,x=p%d;while(x!==1){x=x*p%d;k++;if(k>1e5)throw Error("ord");}return k;}
const phi=n=>Array.from({length:n},(_,i)=>i+1).filter(x=>gcd(x,n)===1).length;
let classes=0,checks=0;
for(const [p,r,m,W,g] of [[2,2,3,10,1],[2,3,3,10,1],[2,3,4,10,2],[2,4,3,12,2],[3,2,3,12,1],[3,3,2,14,2],[5,1,3,10,1]]){
 const q=p**r,{R,powers,pow,add,sub,log}=field(p,r*m),Q=R/(q-1),hist=new Map(),clean=new Map();
 for(let j=1;j<Q;j++){
  const D=Q/gcd(Q,j);
  if(Array.from({length:m-1},(_,i)=>i+1).some(d=>m%d===0&&((q**d-1)/(q-1))%D===0))continue;
  const e=ord(p,D);hist.set(e,(hist.get(e)??0)+1);
 }
 for(const [e,n] of hist){
  let pred=0;
  for(let D=2;D<=Q;D++)if(Q%D===0&&ord(p,D)===e&&!Array.from({length:m-1},(_,i)=>i+1).some(d=>m%d===0&&((q**d-1)/(q-1))%D===0))pred+=phi(D);
  if(pred!==n)throw [p,r,m,e,pred,n];classes++;
 }
 for(let z=1;z<R;z++)if(gcd(z,R)===1){
  const u=powers[(z*g)%R],idx=log[sub(u,1)],D=Q/gcd(idx,Q);
  if(D<=1||Array.from({length:m-1},(_,i)=>i+1).some(d=>m%d===0&&((q**d-1)/(q-1))%D===0))continue;
  const e=ord(p,D),matches=[];
  for(let j=-W;j<=W;j++){
   const v=powers[(j*z%R+R)%R];if(v===1||((log[sub(v,1)]-idx)%Q===0))matches.push(j);
  }
  const allowed=[0];let z0=g;while(z0%p===0)z0/=p;
  let phase=1,n0=g/z0;while(n0%p**e===0)n0/=p**e;
  for(let k=n0*z0;k<=W;k*=p**e)allowed.push(k);
  if(allowed.some(v=>!matches.includes(v)))throw [p,r,m,z,e,matches,allowed];
  if(String(allowed)===String(matches))clean.set(e,(clean.get(e)??0)+1);checks++;
 }
 console.log({p,r,m,W,g,hist:[...hist],clean:[...clean]});
}
console.log({classes,checks});
```
