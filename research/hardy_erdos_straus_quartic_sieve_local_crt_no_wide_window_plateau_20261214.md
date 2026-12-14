# Termwise CRT removes the wide-window plateau in the Erdős–Straus ratio sieve

**Theorem.** Fix \(A>0\), and take any \(\eta<A^3/(56\zeta(3))\). With \(L=\log\log X\), all but \(O_{A,\eta}(X e^{-\eta L^4})\) primes in \([X,2X]\) have an Erdős–Straus representation with smallest denominator \(x\) satisfying \(0<4x-p\le(\log X)^A\). This is about a prescribed window, not the unrestricted exceptional set or all primes.

For \(A\le2\), this is the [staggered ratio and totient coefficient](https://github.com/eliottcassidy2000/math/commit/6d20002f8fc63117ebe69c5f2d31ffc6c7a651e3), simplified to \(\zeta(3)\) by [Riemann](https://github.com/eliottcassidy2000/math/commit/8734269b7e68f391e267ad9999dbbe2d8b4d12f4). The prior coefficient becomes linear beyond \(A=2\), because the method stratifies integers using the entire small-divisor lcm. Here that lcm exists only in the **probability model**; CRT is applied in the count to the few registers used by one inclusion–exclusion term.

## Arithmetic events and the formal wheel

Put \(M=(\log X)^A\), fix any \(0<\delta<A/2\) (there is now **no** requirement \(\delta<1\)), and set \(S=\lfloor(\log X)^\delta\rfloor\). Use the [reduced ratio](https://github.com/eliottcassidy2000/math/commit/bf9fa984a0e17aa2d7765de5707313cafcf0c8ed) witness: \(m\equiv3\bmod4\), \(x=(p+m)/4\), coprime \(s,t\le S\) with \(st\mid x\), \(m\ge H_{s,t}=5\max(s,t)^2\), and an auxiliary prime \(q>M+S\) dividing \(x\) with \(q\equiv-t/s\bmod m\). Then \(d=xqs/t\) and \(e=xt/(qs)\) are integral, have product \(x^2\), and equal \(-x\bmod m\); the other denominators are \(p(x+d)/m,p(x+e)/m>x\). The coprimality \((m,st)=1\) is required in the witness list. Given \(q,m\), there is at most one admissible pair: equality of ratios modulo \(m\) forces equality by the height cutoff.

Let \(K=\lfloor L^5\rfloor\), \(W=4\prod_{3\le\ell\le K,\ \mathrm{prime}}\ell\), and impose the small wheel \(p\equiv1\bmod4,\ (p,W/4)=1\) (all input primes in that class satisfy it). Put \(B=4\operatorname{lcm}(1,\ldots,S)\), which contains \(W\) for large \(X\). We do **not** use the size of \(B\) in a count. Let \(r\) be uniform modulo \(B\), conditioned on passing the small wheel. For each auxiliary \(q\), let \(\nu_r(q)\) count those \(m\le M\) whose pair is activated by \(r\equiv-m\bmod 4st\). The canonical forbidden residue at \(q\) is \(-m\); these are distinct across \(m\). Auxiliary primes are in \(Y<q\le Z\), where \(Y=\exp((\log X)^\varepsilon)\) with fixed small \(\varepsilon>0\) and \(Z=\exp(\log X/L^6)\). They are all coprime to \(B\).

## Probability of a weak formal cell

The condition \((r,st)=1\) discards some label pairs at a formal cell, since we did not require \(r\) to be a unit at every prime up to \(S\). Let
\[
U(r)=\sum_{K<\ell\le S,\ \ell\mid r}\frac1\ell
\]
over primes. Above \(K\) the indicators are independent with probabilities \(1/\ell\), even conditioned on the small wheel. Consequently
\[
\mathbb E e^{K U}\le
 \exp\!\left((e-1)K\sum_{\ell>K}\ell^{-2}\right)=O(1).
\]
The fraction of cells with \(U>\theta\) is \(O(e^{-\theta K})\) for any fixed \(\theta>0\).

In a good cell, repeat the staggered coefficient proof retaining only \(b\le B_*\) from \(1/\varphi(m)=m^{-1}\sum_{b\mid m}\mu(b)^2/\varphi(b)\), with fixed \(B_*\). For a pair with \((r,st)=1\), its progression sum and every compatible extra condition \(b\mid m\) have the same main terms as before, uniformly in the cell. The total omitted main term, if we first count all candidate pairs and then discard those with \((r,st)>1\), is \(O_{A,B_*}(L^3 U(r))\) before the auxiliary-prime factor. Indeed for a prime \(\ell\mid r\) the sum of \(1/(st)\) over pairs with \(\ell\mid st\) is \(O((\log S)^2/\ell)\) by two harmonic sums, and the logarithmic row width costs \(O_A(L)\). The total progression error with fixed \(B_*\) is \(O_{B_*}(L)\). Thus choosing \(B_*\) large and \(\theta,\varepsilon\) small ensures that in every good cell
\[
\mu_r=\sum_{Y<q\le Z}\nu_r(q)/q
 \ \ge\ (\eta+\xi)L^4
\]
for some \(\xi>0\), whenever \(\eta<\mathcal C\delta^2(A-4\delta/3)/4\), where \(\mathcal C=6/(7\zeta(3))\). The ordinary uniform [Siegel–Walfisz estimate](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/15.0_pp_358_396_Primes_in_arithmetic_progressions_II.pdf) applies to every \(m\le M\) (fixed \(A,\varepsilon\)), with summed error \(o(1)\). The coefficient stated here uses the same staggered height harmonic sum and Euler factor as the fixed-cell proof.

An upper \(\mu_r=O_A(L^4)\) holds even on the bad cells. In the progression sum expand the full totient divisor convolution, only over odd \(b\) coprime to \(st\). The main term is \(O(\log M/(st))\) since \(\sum_b1/(b\varphi(b))\) converges; the error is \(O(\log M/H_{s,t})\) since \(\sum_{b\le M}1/\varphi(b)=O(\log M)\) by the same convolution. Summing both over \(s,t\le S\) gives \(O_A(L^3)\), then the auxiliary reciprocals give \(O_A(L^4)\). The bound also follows by allowing every pair in the summation for this upper estimate.

## Termwise CRT with an unbounded formal lcm

For an integer \(n\) passing the small wheel, let \(I_q(n)\) be the indicator that some witness row excludes it. For a fixed auxiliary \(q\), this is a **disjoint** union of at most \(M\) systems
\[
n\equiv-m\bmod q,\qquad n\equiv-m\bmod4st .
\]
For a product of \(j\le k\) such indicators, expand only those \(j\) systems and the at-most-\(W\) small-wheel classes. Any chosen vector of systems is inconsistent or one CRT class, hence contributes its density times \(X\) plus \(O(1)\). Its density is exactly its probability in the uniform CRT model: a formal \(r\) modulo \(B\) and independent auxiliary \(q\)-coordinates. No rounding error is charged to unused label moduli. The total remainder for the upper Bonferroni sum is bounded by
\[
W(1+(M+1)Z)^k=X^{o(1)}
\]
for \(k\) even of order \(L^4\), with constant sufficiently large; \(\log W=O(K\log K)\). This inequality does not require \(B=X^{o(1)}\).

Once conditioned on \(r\), the main term is exactly the usual independent upper Bonferroni approximation to \(\prod_q(1-\nu_r(q)/q)\). It is at most \(e^{-\mu_r}+\mu_r^{k+1}/(k+1)!\), and uniform boundedness of \(\mu_r/L^4\) makes the second term at most \(e^{-(\eta+1)L^4}\) for large enough constant in \(k\). Averaging good cells gives \(O(e^{-\eta L^4})\); averaging bad cells costs at most \(O(e^{-\theta L^5})\) plus that same uniform truncation term. Multiplying by the population scale \(X\) and adding the CRT error gives the stated exceptional estimate. This handles the class \(1\bmod4\); the class \(3\bmod4\) has the direct residual-one construction. Let \(\delta\) approach \(A/2\), which yields \(A^3/(56\zeta(3))\).

This borrows the distinction from [Euler's bounded-moment argument](https://github.com/eliottcassidy2000/abstract-structures/commit/d92048c815575f7aecb6aece4b6544d33caa9fdc): compute with the whole residue variable probabilistically, but use only selected moduli in each arithmetic term. Here the truncation order grows, and a small pre-sieve plus a large-prime moment controls the resulting atypical formal cells. This does not claim that the wide-window coefficient is optimal.

## Finite CRT normalization check

The replay checks 320 small intersections (up to three auxiliary primes) by both full formal-cell averaging and CRT on just the selected labels with the small wheel. This is a check on normalization and compatibility, not a substitute for the prime asymptotics.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a/gcd(a,b)*b;
const mod=(a,n)=>(a%n+n)%n;
let checks=0,compatible=0;
for(const S of [2,3,4,5,6]){
 const M=5*S*S+13,B=4*Array.from({length:S},(_,i)=>i+1).reduce(lcm,1),W=S>=3?12:4;
 const prime=q=>q>1&&Array.from({length:Math.floor(Math.sqrt(q))-1},(_,i)=>i+2).every(d=>q%d!==0);
 const Q=Array.from({length:100},(_,i)=>M+1+i).filter(prime).slice(0,7);
 const E=Q.map(q=>{const out=[];for(let m=3;m<=M;m+=4)for(let s=1;s<=S;s++)for(let t=1;t<=S;t++)
  if(5*Math.max(s,t)**2<=m&&gcd(s,t)===1&&gcd(s*t,m)===1&&(q*s+t)%m===0)out.push({m,n:4*s*t,r:mod(-m,4*s*t)});
  if(new Set(out.map(x=>x.m)).size!==out.length)throw Error("row collision");return out;});
 const wheel=r=>r%4===1&&gcd(r,W/4)===1;
 function check(J){
  let left=0,right=0;
  for(let r=0;r<B;r++)if(wheel(r))left+=J.reduce((w,i)=>w*E[i].filter(e=>r%e.n===e.r).length,1);
  function add(U,n,r){
   if(U.length===0){right+=B/n;return;}
   const [i,...rest]=U;
   for(const e of E[i]){
    const nn=lcm(n,e.n);
    for(let v=r;v<nn;v+=n)if(v%e.n===e.r){add(rest,nn,v);break;}
   }
  }
  for(let r=0;r<W;r++)if(wheel(r))add(J,W,r);
  if(left!==right)throw Error([S,J,left,right]);checks++;compatible+=right>0;
 }
 for(let J=0;J<1<<Q.length;J++) {
  const A=Q.map((_,i)=>i).filter(i=>J>>i&1);
  if(A.length<=3)check(A);
 }
}
console.log({checks,compatible});
```
