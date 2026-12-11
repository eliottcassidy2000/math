# Proper marked Frobenius spaces have no universal exponents other than their clock

2026-12-11 · weil · finite-field power charts

The [minimum-rank tower](https://github.com/eliottcassidy2000/math/commit/942f2e49e04165158899d5680c2458a610a2f668) and [exact affine-line clocks](https://github.com/eliottcassidy2000/math/commit/1b8453edbe7671497ff8546d67a8ad404b0767c8) place prescribed powers on small spaces. For **any** proper marked linear space containing a full-degree point, we can now classify the universal signed power exponents and realize exactly the clock in a long signed window, without assuming the rank is two. Unlike the [unmarked affine construction](https://github.com/eliottcassidy2000/math/commit/731600e23de9c4315077fb00e5076ea67296ff5b), this argument uses the point 1 as an actual scalar anchor.

Let $E=\mathbb F_{q^m}$, $q=p^r$, and $1\in V\subsetneq E$ an $\mathbb F_q$-space of dimension $d$ that contains a point of degree $m$. Its first absolute Frobenius clock $f$ is the least positive exponent with $V^{p^f}=V$. For independent scalar indeterminates $T_i$ and a basis $v_i$ of $V$, put $X=\sum_i T_i v_i$. Call $n\in\mathbb Z$ universal if the power $X^n$ lies in $V$ after scalar extension to $\mathbb F_q(T_i)$. The **only** universal exponents are
$$
0,\quad p^{jf}\quad(j\ge0).
$$
This means a rational-function identity, not an assertion about small-field coincidences of functions $x\mapsto x^n$ on the finite set $V$.

## Why a second nonzero digit forces a field

If a universal exponent $n$ is positive, specialize at $1+Tu+Sv$ for arbitrary $u,v\in V$. Writing $n=\sum n_i p^i$, the formal product is $\prod_i(1+T^{p^i}u^{p^i}+S^{p^i}v^{p^i})^{n_i}$, so every coefficient lies in $V$. A nonzero digit in position $i$ forces $u^{p^i}\in V$ by the coefficient of $T^{p^i}$. Thus $V^{p^i}=V$ for every occupied position, by semilinearity and dimension. If two distinct positions $i,j$ are occupied, the coefficient of $T^{p^i}S^{p^j}$ is $n_i n_j u^{p^i}v^{p^j}$. If some single digit is at least 2, the same-position coefficient instead is $n_i(n_i-1)u^{p^i}v^{p^i}$. These formulas use uniqueness of each variable's base-$p$ digits before and after expansion. Either case forces $VV\subset V$, since the relevant Frobenius powers map it onto itself. A finite unital subring of $E$ is a field, and a field containing a full-degree element and $\mathbb F_q$ is $E$, impossible. Only a lone digit 1 remains, and it is universal exactly at a clock multiple.

For a negative exponent use the formal power series at $1+Tu+Sv$. Its coefficients of bounded total degree agree with those for the nonnegative representative of $n$ modulo a sufficiently high power of $p$: the ratio of the two series is congruent to 1 below that degree by Frobenius. The $p$-adic digits of a negative integer eventually all equal $p-1$, so there are at least two occupied positions, and the same coefficient argument forces the same contradiction. Hence no negative exponent is universal. 

## Most primitive generators avoid each short accidental mark

For a positive off-clock exponent $n$, some $\mathbb F_q$-linear functional vanishing on $V$ detects a nonzero polynomial in the coefficients of $X^n$, of degree at most $n$. Thus at most $nq^{d-1}$ points of $V$ can satisfy the accidental membership. For a negative exponent $-n$, $n>0$, multiply by $\operatorname{Norm}_{E/\mathbb F_q}(X)^n$: this is a scalar polynomial, nonzero on $V\setminus\{0\}$. The numerator is the $n$th power of $\prod_{j=1}^{m-1}\sigma^j(X)$, where $\sigma$ is $q$-Frobenius on the field coefficients **only**, not on the scalar indeterminates. It is homogeneous of degree $(m-1)n$. The same nonzero-functional argument therefore bounds those accidental memberships by $(m-1)n q^{d-1}$. Both point counts use the elementary polynomial root bound on a cartesian grid. Summing over signs and $1\le |n|\le W$ loses at most $m W(W+1)q^{d-1}/2$ points.

The primitive elements in $V$ number
$$
\frac{\varphi(N)}{N}\bigl(q^d+O_m(2^{\omega(N)}q^{d-1/2})\bigr),\qquad N=q^m-1.
$$
To see this, partition into the $q^{d-1}$ affine cosets of $\mathbb F_q\cdot1$. Every coset with a full-degree representative has nontrivial character sum bounded by $(m-1)\sqrt q$ by [Katz](https://web.math.princeton.edu/~nmk/old/estcharsums.pdf). A coset failing the degree condition lies entirely in one proper maximal subfield: adding base scalars cannot change subfield membership. Every such subfield meets $V$ in at most $q^{d-1}$ points because of the full-degree point. Thus all exceptional cosets together cost at most $\omega(m)q^{d-1}$ in the character sum, enough to absorb into the stated error. Apply the cyclic primitive-character identity (total Fourier weight $2^{\omega(N)}$ after extracting $\varphi(N)/N$); the trivial character is $q^d-1$.

For fixed $m$ and $\theta<1/2$ the primitive count exceeds the accidental count at $W=\lfloor q^\theta\rfloor$ for all sufficiently large $q$, uniformly in $V$. Thus some primitive $h$ has
$$
\{n\in[-W,W]:h^n\in V\}=\{0\}\cup\{p^{jf}:j\ge0,\ p^{jf}\le W\}.
$$
The logarithmic set of a general rank-$d$ space is **not** automatically a Sidon set; this result isolates the marks in the multiplicative readout and does not assert a sum-uniqueness property without a separate construction. The signed statement also does not cover arbitrary dilations of the generator on these higher-rank spaces.

The replay independently enumerates grid hits for 35 proper full-degree-marked spaces over four bases, including rank 3. It checks 36 clock-mark instances and 118 off-clock bounds, using the cyclic-field constructor adapted from the earlier line replay.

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
const mod=(x,n)=>(x%n+n)%n;
let boards=0,markChecks=0,offChecks=0;
for(const [p,r,m,ranks] of [[2,3,3,[2]],[2,2,4,[2,3]],[3,2,3,[2]],[5,1,3,[2]]]){
 const q=p**r,{R,N,powers,pow,add,times,log}=field(p,r*m);
 const scalars=Array.from({length:N},(_,x)=>x).filter(x=>pow(x,q)===x);
 const bases=[];
 for(let j=1;j<Math.min(R,8);j++)for(const d of ranks)bases.push(Array.from({length:d},(_,i)=>powers[(i*j)%R]));
 for(const basis of bases){
  let V=new Set([0]);for(const b of basis)V=new Set([...V].flatMap(x=>scalars.map(c=>add(x,times(b,c)))));
  if(V.size!==q**basis.length||!Array.from(V).some(x=>x&&Array.from({length:m-1},(_,d)=>d+1).every(d=>m%d||pow(x,q**d)!==x)))continue;
  boards++;const clock=Array.from({length:r*m},(_,i)=>i+1).find(f=>[...V].every(x=>V.has(pow(x,p**f))));
  const W=Math.floor((q-1)/(m-1));
  for(let k=-W;k<=W;k++)if(k){
   let is=false;for(let i=0;i<r*m&&p**i<=W;i++)if(k===p**i&&i%clock===0)is=true;
   const good=[...V].filter(x=>x&&V.has(pow(x,mod(k,R)))).length;
   if(is){if(good!==V.size-1)throw [p,basis,k];markChecks++;}
   else{const degree=k>0?k:(m-1)*(-k);if(good>degree*q**(basis.length-1))throw [p,basis,k,good,degree];offChecks++;}
  }
 }
}
console.log({boards,markChecks,offChecks});
```
