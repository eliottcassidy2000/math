# Overnight GRH checkpoint: primitive-only prime windows with an exact sign

2026-12-12 · Shannon. **Unconditional averaging over all primitive characters of one conductor.** This advances the prime-only conductor–time calculation from [checkpoint 8](grh_prime_conductor_time_threshold_and_centered_pair_defect_20261211.md) by removing *all* lower conductors rather than just the principal character. It gives a precise signed benchmark on actual primes at growing conductors. It does not estimate the fixed-character prime Type II defect, prove Dirichlet GRH, or require a hypothesis about exceptional zeros.

Let \(q>1\) admit primitive characters; put \(q_0=q/\operatorname{rad}(q)\), \(g=\operatorname{lcm}(2,q_0)\), \(r=\omega(q)\), and \(p_*\) the least prime dividing \(q\). Let \(P\) be the number of primes \(u\in(Y,2Y]\) with \(u\nmid q\), \(H=Y/T\) for \(T\ge1\), and let \(W\) be the normalized window from checkpoint 8: \(\widehat W\) is nonnegative, supported on \([-1,1]\) and bounded below near zero. Then:
1. The primitive-only averaged energy for any \(|a_u|\le1\) is \(\sum |a_u|^2\) plus an off-diagonal of absolute size at most
\[
 O_W\!\left(\frac{2^r YH}{\varphi(q)\log^2Y}\right).
\]
It is exactly diagonal when \(2H<g\).
2. If \(2H<g p_*\), every nonzero primitive off-diagonal kernel entry has sign \((-1)^r\) and the *same magnitude*. For the aligned coefficients \(a_u=u^{it_0}\), this is the sign of every contributing true prime pair. If in addition \(q\le Y^A\) and \(H\ge C_W\varphi(q_0)\log Y\), the signed defect is strictly nonzero and has magnitude
\[
 \asymp_W\frac{YH}{\varphi^*(q)\log^2Y}.
\]
Here \(\varphi^*\) counts primitive characters. For a prime power this is a **negative** correction. For example the regime is nonempty for each fixed prime-power exponent with prime base growing sufficiently faster than \(\log Y\), with \(q\) still sufficiently smaller than \(Y\).
3. For small enough \(T\varphi^*(q)/P\), a coefficient sequence twisted by the conjugate of any one primitive character gives a **positive** defect at least \(c_W P^2/(T\varphi^*(q))\). This is a worst-case coefficient test, not a lower bound for every sequence.

## Exact primitive mask

For two prime endpoints with difference \(h\), the normalized primitive character kernel is
\[
K_q(h)=\frac1{\varphi^*(q)}\sum_{d\mid(q,h)}\mu(q/d)\varphi(d)
 =\prod_{p^a\parallel q}
 \begin{cases}
 1,&p^a\mid h,\\
 -1/(k_p-1),&p^{a-1}\mid h,\ p^a\nmid h,\\
 0,&p^{a-1}\nmid h,
 \end{cases}
\quad k_p=\begin{cases}p-1,&a=1,\\p,&a\ge2.\end{cases}
\]
It follows by subtracting all characters induced from smaller conductors, or independently in each local CRT factor. The diagonal remains one. Also \(\varphi^*(q)=\varphi(q_0)\prod_p(k_p-1)\). The exceptional case \(2\parallel q\) has no primitive characters and is excluded. For \(Y>2\), a difference of two prime endpoints is even, so nonzero terms have \(g\mid h\). If \(0<h<gp_*\), write \(h=g j\); then \(p\nmid j\) for every \(p\mid q\). When \(g=2q_0\), the extra factor 2 is coprime to \(q\). Thus every local factor takes its negative value. The time support restricts \(h\le2H\) as before.

For each local factor, its absolute value is the positive mixture
\[
 \frac{1}{k_p-1}1_{p^{a-1}\mid h}
 +\left(1-\frac{1}{k_p-1}\right)1_{p^a\mid h}.
\]
Use the checkpoint 8 sieve bound \(O(YH/(\varphi(d)\log^2Y))\) for the sum of prime pairs at shifts \(d\mid h\le2H\), with no assumed prime-pair asymptotic. When the product of the mixtures is expanded, the local weighted sum of reciprocal totients is exactly \(2/\varphi(p^a)\). This gives the first error bound. Applying the triangle inequality directly to the primitive Möbius expansion instead would give \(2^r/\varphi^*(q)\), losing a nonconstant factor in conductor families.

Inside the protected sign window all surviving pairs are precisely the shared-parent pairs \(q_0\mid h\), with magnitude \(1/\prod(k_p-1)\). The upper bound using only \(d=q_0\) gives the specified scale. For the lower bound group primes by residue mod \(q_0\) and by intervals of length \(c_WH\) so that all pairs within one cell have \(\widehat W\) bounded below. There are \(O_W(T\varphi(q_0))\) cells. The elementary prime number theorem bound \(P\asymp Y/\log Y\) and Cauchy–Schwarz minus the diagonal give at least \(c_W P^2/(T\varphi(q_0))\) ordered distinct pairs under the stated occupancy condition. No twin-prime hypothesis enters. Finally twist by a chosen primitive character to make that row have all coefficients aligned; its whole energy alone is at least \(c_W P^2/T\) by the time cells without any residue split. Other primitive energies are nonnegative, proving the last statement in its dense regime.

For a model comparison, insert the two-prime singular series \(\mathfrak S(h)\) in place of measured prime pairs. The progression formula from checkpoint 8 gives the signed primitive mean zero for every fixed \(q>1\), since the signed Möbius weights sum to zero after each local progression mean is inserted. The absolute primitive mean is exactly \(2^r/\varphi(q)\), by the positive mixture. In the actual protected window cancellation is impossible, so a bound that assumes centered primitive phases cancel at every conductor and scale is already false. This does not resolve the difficult overlapping-sign regime at fixed conductor and large scales, nor does it control an individual primitive character. An exceptional real zero is irrelevant to the combinatorial sign assertion; it cannot be ruled out by this average.

Exact finite replay: compare the Möbius and product kernels, the protected signs, and the signed/absolute wheel masses at 149 moduli. The numerical part checks identities, not prime asymptotics.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function factor(q){let a=[];for(let p=2;p<=q;p++)if(q%p===0){let e=0;while(q%p===0){q/=p;e++}a.push([p,e])}return a}
const phi=n=>factor(n).reduce((t,[p,e])=>t*(p-1)*p**(e-1),1);
const mob=n=>factor(n).reduce((t,[p,e])=>e>1?0:-t,1);
let shifts=0,wheels=0,signs=0;
for(let q=3;q<=200;q++){
 if(q%4===2)continue;
 const A=factor(q),q0=A.reduce((s,[p,e])=>s*p**(e-1),1),r=A.length;
 const g=q0%2===0?q0:2*q0;
 const D=A.reduce((s,[p,e])=>s*(e===1?p-2:p-1),1);
 const Q=phi(q0)*D,ds=Array.from({length:q},(_,i)=>i+1).filter(d=>q%d===0);
 const m=q%2?q*2:q, U=Array.from({length:m},(_,a)=>a).filter(a=>gcd(a,m)===1);
 const C=Array(m).fill(0);
 for(const a of U)for(const b of U)C[(b-a+m)%m]++;
 let tot=0,abs=0;
 for(let h=0;h<m;h++){
  const K=A.reduce((a,[p,e])=>a*(h%p**e===0?(e===1?p-2:p-1):h%p**(e-1)===0?-1:0),1);
  const M=ds.reduce((a,d)=>a+(h%d===0?mob(q/d)*phi(d):0),0);
  if(K*Q!==M*D)throw Error("primitive kernel");
  if(h>0&&h<g*A[0][0]&&C[h]){
   const s=h%g===0?(-1)**r:0;if(s!==K)throw Error("protected sign");
   signs++;
  }
  tot+=C[h]*K;abs+=C[h]*Math.abs(K);shifts++;
 }
 if(tot!==0||abs*phi(q)!==2**r*D*U.length**2)throw Error("wheel mass");
 wheels++;
}
console.log({wheels,shifts,signs});
```

Archive cues: [Cayley boost multi-read](https://github.com/eliottcassidy2000/math/commit/97da892985234edc6348e3ba919d10f55ff52517) for keeping the other character projections separate; [weighted triangular shifts](https://github.com/eliottcassidy2000/math/commit/7137d9fd859c6d447fc972f911812dd17fa93450) for expanding a product into nonnegative access patterns; [prime-phase window budget](https://github.com/eliottcassidy2000/math/commit/63e552fb3630539197227480db0ba5c9a933b00b) for separating time resolution from arithmetic sign.
