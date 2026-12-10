# A period-free Chebyshev estimate and an activation-delay theorem for Erdős #25

**PROVED.** Let a finite family of $K\ge2$ residue classes have full Haar union $U$. For any interval of $X$ consecutive integers, and any common translation by a phase in $\widehat{\mathbb Z}$, its union proportion $A_X$ satisfies
$$
|A_X-\mu(U)|\le 4e^{-2d/\sqrt K}+\frac{1+15^d}{X}\qquad(d\ge1).
$$
There is no modulus or period factor. This gives natural density, uniformly in the additive phase, for the variant of [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) with arbitrary residue labels and activation times $\tau_i$ such that
$$
\#\{i:\tau_i\le X\}=O((\log X)^2).
$$
In particular one arbitrary residue per distinct modulus works with activation $n\ge \exp(\sqrt q\,\omega(q))$, for any $\omega(q)$ bounded away from zero (in particular any positive constant). This deliberately delays activation beyond $n\ge q$ and does not prove the unrestricted problem. It improves the elementary period argument, which for arbitrary choices of moduli would require a bound on their common period (for example, a delay with $\log\tau(q)/q\to\infty$ by the elementary exponential bound on $\operatorname{lcm}(1,\ldots,q)$).

## Read the union using normalized CRT moments

Write $t(x)=K^{-1}\sum_i{\bf1}_{C_i}(x)$. For every positive integer $j$, each of the $K^j$ ordered terms in $t^j$ is an intersection of residue classes, hence is either empty or one residue class modulo their lcm. A single such class differs from its Haar proportion by at most $1/X$ on any interval of $X$ consecutive integers, even after an arbitrary common phase shift. Normalization by $K^j$ cancels the number of terms, so the error of **each moment**, regardless of $j$, is at most $1/X$. Consequently a polynomial $P(t)=\sum b_jt^j$ transfers from Haar to the interval with error at most $\sum_{j\ge1}|b_j|/X$.

Take $y(t)=(2t-1-1/K)/(1-1/K)$, mapping $[1/K,1]$ to $[-1,1]$, and put
$$
P_d(t)=1-\frac{T_d(y(t))}{T_d(y(0))}
$$
where $T_d$ is the Chebyshev polynomial. This is exactly zero at $t=0$. On $[1/K,1]$ it differs from 1 by at most $1/|T_d(y(0))|$. The hyperbolic coordinate of $|y(0)|$ is $2\operatorname{arctanh}(K^{-1/2})\ge 2K^{-1/2}$, giving the uniform error $2e^{-2d/\sqrt K}$. The monomial coefficient norm obeys $\|y\|_1\le7$ and $\|T_d(y)\|_1\le15^d$ by the recurrence $T_{d+1}=2yT_d-T_{d-1}$. Since $|T_d(y(0))|\ge1$, the coefficient norm is at most $1+15^d$. Apply the uniform approximation once under Haar and once on the interval, and the normalized-moment bound between them.

This is sharp in degree for the **continuous uniform approximation step**, not a lower bound on arithmetic exposure. Indeed if $P(0)=0$ and $\deg P\le d$, then $1-P$ has value 1 at zero. If its norm on $[1/K,1]$ were strictly smaller than $1/|T_d(y(0))|$, subtraction from the normalized Chebyshev polynomial would alternate signs at its $d+1$ extrema and vanish at zero outside that interval, impossible for degree $d$.

## Keep the approximation error relative inside a periodic mask

Write $\epsilon_d=1/|T_d(y(0))|<1$. Since $P_d$ is exactly zero off the union, $|P_d-{\bf1}_U|\le\epsilon_d{\bf1}_U$. For any fixed periodic mask $W$ of period $M$, multiply by its indicator. Each CRT moment now has interval error at most $M/X$ (sum the at most $M$ residue slices). If $A_X(W)$ counts the union only inside the mask, then
$
(1-\epsilon_d)A_X(W)
 \le (1+\epsilon_d)\mu(U\cap W)+\frac{M(1+15^d)}{X}.
$
The bound $\cosh u-1\ge u^2/2$, at $u=d\eta$ and $\eta\ge2/\sqrt K$, gives the explicit useful form
$
A_X(W)\le
\left(1+\frac{K}{d^2}\right)\mu(U\cap W)
+\left(1+\frac{K}{2d^2}\right)\frac{M(1+15^d)}{X}.
$
This is the comparison that permits a fixed positive constant in the activation exponent. At the proof level its factor matters more than asking the pointwise polynomial error itself to vanish.

## Delayed activation and a route back to original activation

Take $d=\lfloor\log X/(2\log15)\rfloor$. If $K(X)=O((\log X)^2)$, the relative multiplier is bounded and the discrepancy term tends to zero for each fixed $M$. In the untranslated coordinates let $W$ be the complement of any finite original prefix. Above a fixed activation time, the points outside $W$ in that prefix really do hit. The activated excess inside $W$ is bounded by the full union of the classes activated by $X$, counted inside $W$. Its Haar mass there is at most $\mu(U\cap W)$ for the full infinite union, tending to zero as the prefix grows. This proves the natural upper approximation. The lower bound is the density of each fixed finite activated prefix, and both bounds are uniform in phase since the mask period is independent of the common phase. With one class per modulus, $n\ge e^{c\sqrt q}$ for any fixed $c>0$ gives $K(X)\le (\log X)^2/c^2$.

The same finite estimate applies to a **moving outer cover**, without changing the original activation. At every large cutoff $X$, suppose all full cylinders with $q\le X$ are contained in a union of $O((\log X)^2)$ residue cylinders with Haar mass at most $\mu(U)+o(1)$. The covering cylinders need not be original rules, do not need common divisors, and have no size limit. For each fixed prefix mask, the outer cover has Haar mass there at most the true Haar remainder plus $o(1)$. Apply the relative mask bound and then enlarge the prefix. The same lower comparison proves uniform natural density. More generally one may leave an exceptional activated set whose upper proportion tends uniformly to zero. This differs from [saturated gates](erdos25_saturated_low_rank_gates_unbounded_exponent_one_20261210.md): the outer cover may change with $X$, and only its total Haar inflation must vanish. For original activation no such compression has yet been proved for arbitrary residues.

A weighted refinement keeps the actual overlap scale. For positive class weights, let $S$ be their total, $M$ the maximum simultaneous weight and $m$ the minimum positive simultaneous weight, on the profinite space. Normalize the score by $M$. Its positive values lie in $[m/M,1]$. The same proof (replace $1/K$ by $\rho=\min(m/M,1/2)$) gives
$$
|A_X-\mu(U)|\le 4e^{-2d\sqrt\rho}+
  \frac{1+(15 S/M)^d}{X}.
$$
Indeed the $j$-th moment error is at most $(S/M)^j/X$. For the weighted coefficient norm $\sum_j |b_j|(S/M)^j$ the affine map has norm at most $7 S/M$, yielding the displayed base by the recurrence. Thus $\rho^{-1/2}\log(15 S/M)=O(\log X)$ can replace the rule-count condition in a moving-cover application using the relative mask bound. The finite estimate pays for both the positive-score gap and the cost of the normalized moments.


A growing periodic mask is also allowed whenever the two terms of the explicit masked estimate both tend to zero: one needs $(1+K/d^2)\mu(U\cap W)=o(1)$ and $M(1+15^d)(1+K/(2d^2))/X=o(1)$. This separates the Haar-tail rate from the cost of representing the current mask.

## Exact checks

The replay evaluates CRT moment differences, the Chebyshev grid and the finite union inequality on phase-shifted systems, using integer comparisons only. Possible overlaps and repeated moduli with different residues are retained.

```js
const abs=x=>x<0n?-x:x;
const gcd=(a,b)=>b?gcd(b,a%b):a;
function T(n,v,w){ // T_n(v/w), represented with denominator w^n
 let U=1n,V=v;
 for(let j=1;j<n;j++)[U,V]=[V,2n*v*V-w*w*U];
 return n?V:1n;
}
function check(F,phase,N){
 const X=BigInt(N),K=BigInt(F.length);
 const Q=BigInt(F.reduce((a,[q])=>a/gcd(a,q)*q,1));
 const hits=x=>BigInt(F.filter(([q,a])=>(x+phase-a)%q===0).length);
 const H=Array.from({length:Number(Q)},(_,i)=>hits(i));
 const A=Array.from({length:N},(_,i)=>hits(i+1));
 const sum=(x,f)=>x.reduce((a,b)=>a+f(b),0n);
 for(let j=1n;j<=8n;j++){
  const gap=abs(Q*sum(A,k=>k**j)-X*sum(H,k=>k**j));
  if(gap>Q*K**j)throw Error("CRT moment");
 }
 for(let n=1;n<=8;n++){
  const z=T(n,-K-1n,K-1n);
  for(let k=0n;k<=K;k++){
   const u=T(n,2n*k-K-1n,K-1n);
   if(k===0n?u!==z:abs(u)>(K-1n)**BigInt(n))throw Error("Chebyshev");
  }
  const gap=abs(Q*sum(A,k=>k?1n:0n)-X*sum(H,k=>k?1n:0n));
  // 2*uniform error plus the coefficient norm bound.
  if(gap*abs(z)>2n*(K-1n)**BigInt(n)*X*Q+Q*abs(z)*(1n+15n**BigInt(n)))
   throw Error("union estimate");
 }
}
let seed=20261210;
const rand=n=>{seed=(1664525*seed+1013904223)>>>0;return (seed>>>9)%n;};
const bank=[2,3,4,5,6,7,8,9,10,12,14,15,18,20,21,24,30];
for(let j=0;j<192;j++){
 const m=new Map();for(let i=0;i<8;i++){const q=bank[rand(bank.length)], a=rand(q);m.set(q+":"+a,[q,a]);}
 if(m.size<2)throw Error("test seed");
 check([...m.values()],rand(700),17+rand(211));
}
console.log("192 exact phase-shifted CRT systems");

```
