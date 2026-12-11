# The operation torus and rational 10: joint odd prime-power defects

**PROVED for every fixed finite list of depths.** The two odd radical registers stay independent even over prime-power cyclotomic bases, including the ramified \(5^a\) levels. Their **trigger congruences**, not the radical registers, create the split/nonsplit dependence. This combines [Nemenyi’s joint squarefree sieve](nemenyi_operation_torus_artin_joint_finite_sieve_20261211.md) with [Ramanujan’s torus-only prime-power result](ramanujan_operation_clock_odd_prime_power_index_law_20261211.md). An infinite squarefree-index sieve is proved in Section 5. The [Artin problem](https://conjectures.io/problems/artinprimitiverootsconjecture-artin-primitive-roots-parts-i) is not settled.

## 1. A joint tail law, valid inside either carrier and either quadratic sign

Put \(\rho=((4+3i)/5)^2\), \(\varepsilon=(-1\mid p)\), and \(T=p-\varepsilon\). Let \(I_T=T/\operatorname{ord}(\rho\bmod p)\) in the norm-one torus, and \(I_R=(p-1)/\operatorname{ord}_p(10)\) in the ordinary multiplicative group. For each odd prime \(\ell\) prescribe two nonnegative fixed depths \(a,b\). Write \(P_\varepsilon(\ell;a,b)\) for the relative prime density of
\(v_\ell(I_T)\ge a,\ v_\ell(I_R)\ge b\) within either fixed sign \(\varepsilon\) and either fixed sign of \((10\mid p)\). Then
\[
\begin{aligned}
 P_+(\ell;a,b)&=\frac{\ell^{-(a+b)}}{\varphi(\ell^{\max(a,b)})},\\
 P_-(\ell;a,b)&=\begin{cases}
 0,&a,b>0,\\
 \displaystyle\frac{\ell^{-(a+b)}}{\varphi(\ell^{\max(a,b)})},
       &ab=0 .
 \end{cases}
\end{aligned}
\]
Use \(\varphi(1)=1\). For finitely many distinct odd \(\ell\), these tails multiply **inside** the fixed carrier/sign class. Exact losses follow by finite differences of the joint tails, not by treating depths of a single register as independent events.

At \(\ell=5\), asking for two factors lost in the torus and one in rational 10 has relative density \(1/2500\) in the split carrier and zero in the nonsplit carrier, for either sign. With the half-order 2-part filter \((10\mid p)=-1\), its density among all primes is \(1/10000\). At \(\ell=3\), the tail \((a,b)=(1,1)\) has relative densities \(1/18\) and zero. Inclusion–exclusion therefore gives the old \(25/72\) density for simultaneous retention of the full 3-parts and the half-order 2-part filter. The deeper laws are not recovered by iterating the squarefree test independently.

## 2. Why adjoining odd roots of both bases remains independent at depth

Let \(m\) be the product of \(\ell^{\max(a,b)}\) over the prescribed primes, \(K=\mathbf Q(i)\), and \(F=K(\zeta_m,\sqrt{10})\). More generally allow any finite abelian \(F/\mathbf Q\) containing these fields; this allows additional fixed congruence conditions. At the two primes over 5 in \(K\), the valuation vectors of \(10,\rho\) are \((1,1)\) and \((2,-2)\) up to the order of the primes. The latter follows from \(\rho=-((2-i)/(2+i))^2\).

Suppose \(u,v\in\mathbf Z\) are not both divisible by an odd prime \(\ell\). Some valuation of \(A=10^u\rho^v\) is not divisible by \(\ell\), because the determinant of the two valuation vectors is \(-4\). If \(y^\ell=A\), extending that valuation to \(K(y)\) forces ramification index divisible by \(\ell\). Hence \([K(y):K]=\ell\). The field \(K(y)/K\) is not Galois: otherwise it contains all roots of the minimal polynomial \(X^\ell-A\), thus \(\zeta_\ell\), whose degree over \(K\) is \(\ell-1>1\) and does not divide \(\ell\). No root \(y\) can therefore lie in an abelian extension of \(\mathbf Q\) containing \(K\). This uses only the original Gaussian valuations, not their multiples in \(F\). It is the simultaneous version of the torus-only nonnormality argument, and repairs the failure of applying the naive valuation argument after adjoining \(\zeta_{25}\).

Let \(E=F(\rho^{1/m},10^{1/m})\). Its relative Galois group embeds in \((\mathbf Z/m)^2\) by the action on these roots. If its image were proper, some character of prime order \(\ell\mid m\) would annihilate it, fixing \((\rho^{1/m})^{v m/\ell}(10^{1/m})^{u m/\ell}\) for a nonzero \((u,v)\bmod\ell\). That would put an \(\ell\)-th root of \(10^u\rho^v\) in \(F\), a contradiction. Thus the kernel is the full two-register group. The extension over \(\mathbf Q\) is Galois since base automorphisms fix 10, either fix or invert \(\rho\), and preserve the roots of unity.

## 3. Conditional Frobenius proof and what survives residue refinements

Fix a base Frobenius in \(F\). Uniform lifts have independent uniform Kummer coordinates at the two bases and at each odd prime. If \(\ell^a\mid p-\varepsilon\), writing \(g=\rho^{1/\ell^a}\) gives \(g^p=\zeta_{\ell^a}^{j}g^\varepsilon\) in the residue field. Consequently \(\rho^{(p-\varepsilon)/\ell^a}=\zeta_{\ell^a}^{j}\); the torus test is exactly \(j=0\). For 10 the same equation uses exponent \(+1\), with trigger \(\ell^b\mid p-1\) and probability \(\ell^{-b}\). These finite-field conditions are conjugacy-invariant, so [Chebotarev](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1996d/cheb.pdf) counts them even when the extension is not abelian.

In the minimal base, the split sign, the odd residues, and the \(\sqrt{10}\) sign are independent: the quadratic conductor 40 does not divide \(4m\). At a split prime both triggers are the same congruence to precision \(\ell^{\max(a,b)}\). At a nonsplit prime positive depths require opposite residues already modulo \(\ell\), so cannot both trigger. This proves the displayed laws. Even after imposing *any* fixed congruence labels compatible with the triggers, one still has independent uniform root-register tests conditional on a fixed refined base Frobenius. Thus no rational-prime congruence can replace the odd radical tests on their eligible classes. Neither this statement nor the density calculation controls the tail of growing \(\ell\).

## 4. Observe partial losses, not just complete splitting

The [cubic trace gate](../../research/operation-torus-cubic-trace-artin-gate.md) and [Euclid’s concurrent full Dickson factor census](euclid_operation_clock_full_dickson_factor_census_20261211.md) explain the torus side of a prescribed depth. For \(m_0=\ell^a\mid T\) and noncentral \(\rho\), the Dickson trace polynomial \(D_{m_0}(X)-14/25\) has \(\ell^{d_0}\) factors of equal degree \(\ell^{a-d_0}\), where \(d_0=\min(a,v_\ell(I_T))\). In fact its roots are the distinct traces of \(g\zeta^j\). Frobenius acts by translation of the index by \(\varepsilon k\), where \(g^p=g^\varepsilon\zeta^k\), and \(\zeta^k=\rho^{T/m_0}\) has order \(\ell^{a-d_0}\). Thus the intermediate types distinguish one lost factor from two even if neither gives a rational root at the deepest level. At \(m_0=3\) the substitution \(U=5X\) gives \(U^3-75U-70\). Factoring a higher-degree polynomial is a structural read, not a faster general order algorithm.

## 5. A genuinely infinite sieve: both odd indices squarefree

The full joint order problem leaves growing **first-power** tests uncontrolled. The growing **square-power** tail is sparse enough to close unconditionally. Under the common half-order 2-part filter \((10\mid p)=-1\), the set of primes at which both odd parts of \(I_T,I_R\) are squarefree has natural prime density
\[
 \boxed{\quad
 \frac14\left[
  \prod_{\ell>2}(1-2u_\ell+v_\ell)
 +\prod_{\ell>2}(1-2u_\ell)\right],
 \quad u_\ell=\frac1{\ell^3(\ell-1)},\quad
 v_\ell=\frac1{\ell^5(\ell-1)}.\quad}
\]
Here the products are over primes. Its value is about \(0.47948687\). The common sign filter has density \(1/2\); the two products separate the split and nonsplit halves of that filter. For the torus alone the corresponding density is \(\tfrac12\prod_{\ell>2}(1-u_\ell)\), about \(0.48945168\).

For a finite cutoff this follows by complementing the two square-depth loss tails. To pass to the limit, if a prime \(\ell>y\) has square dividing either index then \(\ell^2\mid p-1\) or \(\ell^2\mid p+1\). For \(y<\ell\le X^{1/4}\), the [Montgomery–Vaughan Brun–Titchmarsh inequality](https://doi.org/10.1112/S0025579300004708) bounds the number of such primes \(p\le X\) by
\[
 \ll \frac{X}{\log X}\sum_{\ell>y}\frac{1}{\ell(\ell-1)}
 \ll \frac{X}{y\log X}.
\]
For \(X^{1/4}<\ell\le\sqrt{X+1}\), use the elementary bound \(2(X/\ell^2+1)\) per modulus, even counting all integers. The sum is \(O(X^{3/4})\). Consequently the limsup error relative to \(\pi(X)\) is \(O(1/y)\) and tends to zero. The numerical values above are just the Euler products (truncate at 3000 and bound the numerical tail by the sum of \(2u_\ell\)). The same argument permits any fixed finite set of additional first-power or prescribed finite-depth gates, or any system of global exclusion depths at least two. It does **not** permit globally replacing every square test by a first-power test.

The joint finite-depth statement was also obtained concurrently by [Nemenyi](nemenyi_operation_torus_artin_joint_prime_power_depths_20261211.md). The square-tail estimate above is the extra step needed to pass from finite depth data to an infinite prime-density assertion, in this weaker squarefree-index problem.

## Exact replay

The following JavaScript checks 207,488 paired prime-power tests through 30,000 by direct order and power calculations. It also checks 426 Dickson factor profiles through 2,300 by polynomial Frobenius and gcd, including fifteen with genuine intermediate factor degrees. The finite counts are arithmetic controls; the densities follow from the Galois argument, not from extrapolation.

```js
const check=x=>{if(!x)throw Error("exact replay mismatch");};
const mod=(x,p)=>(x%p+p)%p;
const pow=(x,e,p)=>{let a=1;for(;e;e=Math.floor(e/2),x=mod(x*x,p))if(e%2)a=mod(a*x,p);return a;};
const sq=(x,p)=>pow(mod(x,p),(p-1)/2,p)===1?1:-1;
const val=(x,l)=>{let r=0;while(x%l===0){r++;x/=l;}return r;};
function mul([a,b],[c,d],p){return [mod(a*c-b*d,p),mod(a*d+b*c,p)];}
function Tpow(x,e,p){let a=[1,0];for(;e;e=Math.floor(e/2),x=mul(x,x,p))if(e%2)a=mul(a,x,p);return a;}
const is1=([a,b])=>a===1&&b===0;
const prime=x=>{for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true;};
const tr=a=>{while(a.length&&a.at(-1)===0)a.pop();return a;};
const sub=(a,b,p)=>tr(Array.from({length:Math.max(a.length,b.length)},(_,j)=>mod((a[j]||0)-(b[j]||0),p)));
function rem(a,b,p){
 a=[...a];const f=pow(b.at(-1),p-2,p);
 for(let k=a.length-b.length;k>=0;k--){const c=mod(a[k+b.length-1]*f,p);if(c)for(let j=0;j<b.length;j++)a[j+k]=mod(a[j+k]-c*b[j],p);}
 return tr(a);
}
function gcd(a,b,p){while(b.length)[a,b]=[b,rem(a,b,p)];return a;}
function pmul(a,b,f,p){
 const z=Array(a.length+b.length).fill(0);
 for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)z[i+j]=mod(z[i+j]+a[i]*b[j],p);
 return rem(tr(z),f,p);
}
function ppow(a,k,f,p){let b=[1];for(;k;k=Math.floor(k/2),a=pmul(a,a,f,p))if(k%2)b=pmul(b,a,f,p);return b;}
let powers=0,dickson=0,nontrivial=0,carriers=[0,0],joint25=[0,0];
for(let p=7;p<=30000;p+=2)if(prime(p)){
 const e=sq(-1,p),T=p-e,u=pow(25,p-2,p),rho=[mod(7*u,p),mod(24*u,p)];
 const tor=k=>is1(Tpow(rho,k,p)),rat=k=>pow(10,k,p)===1;
 check(tor(T)&&tor(T/2));
 const half=sq(10,p)===-1;check(half===!tor(T/4));
 const row=e===1?0:1;if(half)carriers[row]++;
 for(const l of [3,5,7,11]){
  const ord=(base,test)=>{let cls=base;while(cls%l===0&&test(cls/l))cls/=l;return cls;};
  const d=val(T,l)-val(ord(T,tor),l),f=val(p-1,l)-val(ord(p-1,rat),l);
  for(let a=0;a<=3;a++)for(let b=0;b<=3;b++){
   const ma=l**a,mb=l**b;
   check((d>=a&&f>=b)===(T%ma===0&&(p-1)%mb===0&&tor(T/ma)&&rat((p-1)/mb)));
   if(e===-1&&a&&b)check(!(d>=a&&f>=b));
   powers++;
  }
  if(half&&l===5&&d>=2&&f>=1)joint25[row]++;
  for(let a=1;p<=2300&&l**a<=27;a++){
   const m=l**a;if(T%m)continue;
   let [j,k]=[[2],[0,1]];for(let h=1;h<m;h++)[j,k]=[k,sub([0,...k],j,p)];
   k=sub(k,[mod(14*u,p)],p);
   const L=l**(a-Math.min(a,d));
   check(gcd(k,k.slice(1).map((v,i)=>mod(v*(i+1),p)),p).length===1);
   let x=[0,1];for(let t=1;t<=L;t++){
     x=ppow(x,p,k,p);
     if(t===L)check(gcd(k,sub(x,[0,1],p),p).length===m+1);
     if(L>1&&t===L/l)check(gcd(k,sub(x,[0,1],p),p).length===1);
   }
   if(L>1&&L<m)nontrivial++;dickson++;
  }
 }
}
console.log({powers,dickson,nontrivial,carriers,joint25});
```
