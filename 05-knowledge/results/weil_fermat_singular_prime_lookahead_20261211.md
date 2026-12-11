# Singular Fermat sieve primes have exact lookahead, at most twice the charged precision

The previous [prime-power larger sieve](https://github.com/eliottcassidy2000/math/commit/82f6a6b61aeaa3f20b090fb24a7dd376331d8544) omitted primes $p\mid F_n$ to avoid treating their singular square fibers as simple roots. They can all be included. The important distinction is between the precision at which a square probe is run and the smaller precision at which its surviving center buckets are counted and charged. A probe modulo $p^{2j}$ always gives the **exact** set of $p$-adically extendible buckets modulo $p^j$. The factor two is sharp for general odd-integer difference-of-squares sieves.

## Local theorem

Let $p$ be odd, $N\ne0$, $e=v_p(N)$, $N=p^eu$, and $\chi=(u/p)$. A bucket $c_0\bmod p^j$ is extendible if some $c\equiv c_0\bmod p^j$ in $\mathbb Z_p$ has $c^2-N$ a square in $\mathbb Z_p$. Let $S_j$ be the number of such buckets. Let $m_*$ be the **least** $m\ge j$ for which projecting all solutions of the finite square test modulo $p^m$ to center buckets modulo $p^j$ gives exactly that set. If $h=\lfloor e/2\rfloor$, then:
\[
\begin{array}{c|c|c}
\text{case}&S_j&m_*\\\hline
j\le h&p^j&j\\
j>h,\ e=2h+1&p^j-p^{j-h-1}&\max(j,2h+2)\\
j>h,\ e=2h,\ \chi=-1&p^j-p^{j-h}+\nu_{p,j-h}(-1)&\max(j,2h+1)\\
j>h,\ e=2h,\ \chi=1&p^j-p^{j-h}+\nu_{p,j-h}(1)&j+h .
\end{array}
\]
Here $\nu_{p,\ell}(\chi)$ is the [unit-target square occupancy](https://github.com/eliottcassidy2000/math/commit/82f6a6b61aeaa3f20b090fb24a7dd376331d8544):
\[
 \nu_{p,\ell}(-1)=\tfrac{p-1}{2}p^{\ell-1},\qquad
 \nu_{p,\ell}(1)=\tfrac{p-3}{2}p^{\ell-1}+
 2\left(1+\tfrac{p-1}{2}\sum_{1\le2t<\ell}p^{\ell-2t-1}\right).
\]

**Proof.** If $2v_p(c)<e$, factor out $c^2$; the remaining unit is $1\bmod p$ so it is a square. For $j\le h$, this handles the noncentral buckets. In the central bucket one can arrange a square by taking $c=(p^j+N/p^j)/2$ and its companion $(p^j-N/p^j)/2$, since both terms in the sum are divisible by $p^j$. This also works when $e=2j$. Hence all buckets qualify in this range.

If $e=2h+1$ and $j>h$, the only inadmissible buckets have $c\equiv0\bmod p^{h+1}$: then the valuation of $c^2-N$ is the odd number $e$. This is invisible modulo $p^m$ for $m\le e$, since the difference is then zero, but is excluded at $m=e+1$. If $e=2h$ and $j>h$, the noncentral buckets still pass, and on the central branch write $c=p^h x$. The reduced problem is the unit target $x^2-u$ with $x$ specified modulo $p^{j-h}$. For $m\le2h$ the entire central branch passes. Beyond that, the finite test after dividing by $p^{2h}$ is exactly the square test at precision $m-2h$ in $x$. If $\chi=-1$, it depends only on the first digit, and not all first digits pass. If $\chi=1$, the regular nonzero branches are also decided by the first digit, but at a root of $x^2-u$ the map $x\mapsto x^2-u$ is a bijection onto the multiples of $p$ locally, by simple-root lifting. For any retained precision $\ell\ge2$ it has buckets whose images pass every smaller square test but fail at $\ell$: choose valuation $\ell-1$ and, when this valuation is even, a nonsquare leading digit. Conversely if it passes at $\ell$, it extends, either by the unit square criterion or by lifting to a genuine zero when the image is zero modulo $p^\ell$. Thus $\ell=j-h$ reduced digits are necessary and sufficient, giving the final row. All four bounds are at most $2j$; the odd case $e=2j-1$ attains it.

In particular, when $v_p(N)=1$ there is **no** restriction in the raw mod-$p$ probe, but the mod-$p^2$ probe deletes exactly the bucket $c\equiv0\bmod p$. The deleted bucket corresponds to trying to put a factor of $p$ on both sides of $(c-b)(c+b)=N$. No square-freeness assumption is needed.

## Reinsert the missing factors without double charging

For the Fermat centers $c=a+1+2^{2n+3}k$, $a=2^{2^{n-1}}$, the slot-to-center map permutes the odd-prime buckets. At every $p^j\le Q$ with $p\mid F_n$, use the projected set counted by $S_j$ in the pairwise larger sieve. Charge **only** $\log p$ at depth $j$ and only when $p^j$ divides the slot difference, even when the probe looked beyond $p^j$. The use of deeper digits to identify buckets is not a claim of deeper agreement between two slots. Thus the numerator is the full Chebyshev $\psi(Q)$, and the denominator constant $D_n$ in the [optimized profinite sieve](https://github.com/eliottcassidy2000/math/commit/41de6bbf0a8c6c995b133c11bbda3d24c8579d5e) increases by
\[
 T_n=\sum_{p\mid F_n}(\log p)\sum_{j\ge1}S_j^{-1}.
\]
When $e=1$, the inner sum is exactly $p/(p-1)^2$. For general positive $e$, $p^j(1-1/p)\le S_j\le p^j$ by the table, so the sum lies between $1/(p-1)$ and $p/(p-1)^2$. The rank bound for Fermat factors used in the profinite sieve gives $T_n=O(n^2 2^{-n})$ uniformly. This is a strict improvement at every fixed $n$, but does **not** change the limiting Haar law or the square-root exponent. The example $F_5=641\cdot6700417$ gives a multiplier $e^{-T_5/2}\approx0.99495447$ on the earlier certified leading coefficient.

For each actual odd divisor $p$ of $F_n$ with $p$ prime, $e=v_p(2^{p-1}-1)$. Indeed the order of 2 modulo $p$ is $2^{n+1}$; write $p-1=2^{n+1}t$ with $p\nmid t$ and factor $2^{2^{n+1}}-1=F_n(2^{2^n}-1)$, with the second factor prime to $p$. The geometric sum of $t$ powers is $t\bmod p$, so the valuation is unchanged. This recovers the [classical square-divisor restriction](https://msp.org/pjm/1967/22-3/pjm-v22-n3-p15-s.pdf) and identifies the exact valuation used in the table. It is not a new Fermat factor, a primality certificate, or evidence locating a sixth Fermat prime.

Archive transfers: [cyclic read-cardinality equality and liftability](https://github.com/eliottcassidy2000/math/commit/f896e5ae27b6ee9e30734b3637ebe4e3611f718c) suggests separating a visible ballot from its permitted lift; [exceptional Pollock prime-power centers](https://github.com/eliottcassidy2000/math/commit/ada4017de0a23f4e9ebc658339ab1d0c432b7dad) suggests separating valuation branches before counting; [conditioned prime sieve patterns](https://github.com/eliottcassidy2000/math/commit/abc82a27a97022a058e5baf083f2d00b9eaf36a0) suggests doing all extra work before charging the residual buckets, not increasing the charge.

## Replay

1,972 exact projected-set comparisons include 88 witnesses requiring precisely $2j$ digits. Synthetic targets cover valuations and signs not known to occur at singular Fermat primes. Trial division in the replay also certifies the two stated factors of $F_5$ prime.

~~~js
const mod=(x,p)=>(x%p+p)%p;
const ok=(a,s)=>{if(!a)throw Error(s);};
const squareCache=new Map();
function Sq(q){if(!squareCache.has(q)){
 const s=new Uint8Array(q);for(let x=0;x<q;x++)s[x*x%q]=1;squareCache.set(q,s);
}return squareCache.get(q);}
function projection(p,F,j,m){
 const q=p**m,base=p**j,s=Sq(q),keep=new Uint8Array(base);
 for(let x=0;x<q;x++)if(s[mod(x*x-F,q)])keep[x%base]=1;
 return keep;
}
function model(p,u,e,j){
 const h=Math.floor(e/2), b=p**j, ph=p**h, plus=Sq(p)[u%p]===1;
 const nu=(l)=>{
  if(!plus)return (p-1)*p**(l-1)/2;
  let a=1;for(let t=1;2*t<l;t++)a+=(p-1)*p**(l-2*t-1)/2;
  return (p-3)*p**(l-1)/2+2*a;
 };
 const m=j<=h?j:e%2?Math.max(j,e+1):Math.max(j,plus?j+h:2*h+1);
 const N=j<=h?b:e%2?b-b/(p*ph):b-b/ph+nu(j-h);
 const A=Uint8Array.from({length:b},(_,r)=>{
  if(j<=h)return 1;
  if(e%2)return r%(p*ph)!==0;
  if(r%ph)return 1;
  const q=p**(j-h);
  return Sq(q)[mod((r/ph)**2-u,q)];
 });
 return {m,N,A};
}
let checks=0, sharp=0;
for(const p of [3,5,7,11,13])for(let j=1;p**(2*j)<=400000;j++){
 for(let e=0;e<=2*j+2;e++)for(let u=1;u<p;u++){
  const F=u*p**e,{m,N,A}=model(p,u,e,j), exact=projection(p,F,j,2*j);
  ok(A.every((x,i)=>x===exact[i])&&A.reduce((x,y)=>x+y,0)===N,"saturated count");
  for(let M=j;M<=2*j;M++){
   const probe=projection(p,F,j,M);
   ok((M>=m)===probe.every((x,i)=>x===A[i]),"minimal lookahead");
   checks++;
  }
  if(e===2*j-1){ok(m===2*j,"sharp 2j");sharp++;}
 }
}
for(const p of [641,6700417])for(let d=2;d*d<=p;d++)ok(p%d!==0,"prime");
ok(641n*6700417n===(1n<<32n)+1n,"F5 factorization");
const gain=[641,6700417].reduce((a,p)=>a+Math.log(p)*p/(p-1)**2,0);
console.log({checks,sharp,gain,ratio:Math.exp(-gain/2)});
~~~
