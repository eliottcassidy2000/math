# Erdős 25: a Poisson window law survives the small-modulus tests

**Finite uniform-origin result.** Take a finite bank of pairwise coprime moduli \(q_i\ge2\), arbitrary fixed test phases, quota \(j\to\infty\), and rare load \(\lambda=\sum_i1/q_i=\alpha j+o(j)\), \(0<\alpha<1\) fixed. Write \(\mu\) for the one-site qualifying probability. For an \(X\)-site window with origin uniform on the full CRT period, let \(Y_X\) count sites meeting quota. Uniformly in \(1\le X\le \exp(Cj)\) for each fixed \(C\),
\[
 d_{\rm TV}(\mathcal L(Y_X),\operatorname{Pois}(\mu X))
 \le \exp\!\left[-\left(\tfrac12 I_\alpha+o(1)\right)j\right],
 \qquad I_\alpha=\alpha-1-\log\alpha.
\]
In particular \(X\mu\) may grow, stay bounded, or vanish. The factor \(1/2\) is an upper-bound exponent, not asserted sharp. This extends [Heraclitus's one-hot Poisson result](https://github.com/eliottcassidy2000/math/commit/ad54067f94295e3291222c5cc823b8d7b02d8046) to periodic small-modulus tests and does not resolve the [logarithmic-density question](https://conjectures.io/problems/erdos25-erdos-25) or sample early origins.

## 1. Heterogeneous quota, conditional on small coordinates

Fix the coordinates \(q_i<X\). A site \(s\) then has deterministic small count \(a_s\) and a remaining quota \(k_s=j-a_s\) on independent one-hot tests from the other moduli. Let \(p_i=1/q_i\) for those tests, \(K\) the one-site large-test count, \(\mu_s=\Pr(K\ge k_s)\), \(\tau_s=\Pr(K\ge k_s-1)\), and \(G=\sum_s\mu_s\).

The two-site interpolation in the one-hot result applies unchanged: the derivative of the pair probability is now the probability that the respective counts are \(k_s-1\) and \(k_t-1\). Intermediate two-site distributions still have negative association between the increasing indicators on their distinct groups. Consequently
\[
 0\le-\operatorname{Cov}(I_s,I_t\mid{\rm small})
 \le \tau_s\tau_t\sum_i p_i^2 .
\]
The quota-conditioning coupling also works for differing quotas: requiring site \(s\) to meet its own quota makes its test bits larger in a monotone coupling, leaving the hit counts elsewhere smaller, regardless of their thresholds. By the [negative-relation Stein–Chen bound](https://user.math.uzh.ch/barbour/pub/Barbour/BBrown_PointProcess.pdf), the conditional total variation distance to \(\operatorname{Pois}(G)\), when \(G>0\), is at most
\[
 (1-e^{-G})\,
 \frac{\sum_s\mu_s^2+(\sum_i p_i^2)(\sum_s\tau_s)^2}{G}.
\]
When \(G=0\) the distance is zero.

The small-test load is \(O(\log j)\) uniformly for \(X\le e^{Cj}\), using distinct prime divisors of the coprime moduli. With \(\varepsilon_j=(\log j)^{-1/2}\), a one-site Chernoff bound gives \(\Pr(a_s>\varepsilon_j j)=e^{-\omega(j)}\); a union bound keeps the same estimate for all sites. On the complementary event \(k_s\in[(1-\varepsilon_j)j,j]\) and large-test load \(\lambda_{\rm large}=\alpha j+o(j)\). Chernoff gives \(\max_s\mu_s\le e^{-(I_\alpha+o(1))j}\). The neighboring-mass elementary symmetric sum bound of the one-hot note gives \(\tau_s\le(1+2j/\lambda_{\rm large})\mu_s\) once \(X-1\ge 2j/\lambda_{\rm large}\). There are at least \(\lambda_{\rm large}X\) large tests, so for this range \(k_s\le j\) is feasible for large \(j\). Since \(\sum_i p_i^2\le\lambda_{\rm large}/X\), the conditional bound is \(O_\alpha(j\max_s\mu_s)\). Bounded smaller \(X\) can instead be handled unconditionally by \(d_{\rm TV}\le 2X\mu\). Thus averaging the conditional estimate compares the true law with the **mixed** Poisson law of parameter \(G\) at cost \(e^{-(I_\alpha+o(1))j}\).

## 2. Unmixing costs only the variance of the conditional mean

The small-support calculation of [Erdős's variance note](https://github.com/eliottcassidy2000/math/commit/06c7b3316e6fdeef90c5958079eb0b5620d3352d) gives
\[
 \operatorname{Var}(G)\le O_C(jX)\exp[-(2I_\alpha+o(1))j].
\]
To see the applicability, the centered conditional one-site mean has only Fourier supports on the small coordinates. Their combined squared mass is bounded by \(e^{-\omega(j)}+\Pr(K\ge(1-\varepsilon_j)j)^2\); the exact progression projection bound multiplies each by at most \(O_C(jX)\). No estimate of an exceptional origin's conditional mean is used here. The same note's one-site tilt gives \(\mu=e^{-(I_\alpha+o(1))j}\).

For two Poisson means \(g,m\), their Hellinger affinity is \(e^{-(\sqrt g-\sqrt m)^2/2}\). Cauchy–Schwarz converts this to \(d_{\rm TV}\le|\sqrt g-\sqrt m|\). Averaging, with \(m=EG=X\mu>0\), costs at most
\[
 \mathbb E|\sqrt G-\sqrt m|
 \le \sqrt{\operatorname{Var}(G)/m}
 =\exp[-(\tfrac12 I_\alpha+o(1))j].
\]
This avoids requiring \(G\) close to \(m\) everywhere or paying a factor of the full expected count. It combines three different ingredients: the one-hot pivotal interpolation, [orthogonality by CRT support](https://github.com/eliottcassidy2000/math/commit/06c7b3316e6fdeef90c5958079eb0b5620d3352d), and the archive's [phase-aware core](https://github.com/eliottcassidy2000/math/commit/dba78db772f9011c5f59b5d44102acfc8d61d7c2) distinction between a conditional chart and the unconditional origin.

## Exact checks

The replay checks rational conditional pair bounds and the variance deficit in 3,958 windows, comprising 113,034 site pairs and 113 genuinely varying conditional-mean mixtures. It does not estimate the asymptotic error numerically.

```js
const Qs=[[2,5,7,11],[2,3,7,11,13],[3,4,11,13],[2,3,5,7,11]];
const pow=(n,k)=>n**k;
let windows=0, pairs=0, mixtures=0;
for(const q of Qs)for(let X=2;X<=9;X++) for(let quota=1;quota<=q.length;quota++){
 const sm=q.filter(a=>a<X),la=q.filter(a=>a>=X);
 if(!la.length)continue;
 const R=sm.reduce((a,b)=>a*b,1),P=la.reduce((a,b)=>a*b,1);
 const phase=a=>(3*a+5)%a;
 const tail=[];
 for(let u=0;u<R;u++) {
  const T=Array.from({length:X},(_,i)=>quota-sm.filter(a=>(u+i)%a===phase(a)).length);
  const single=Array(X).fill(0), prev=Array(X).fill(0), co=single.map(()=>Array(X).fill(0));
  let F=0, FF=0;
  for(let v=0;v<P;v++){
   const B=T.map((j,i)=>la.filter(a=>(v+i)%a===phase(a)).length-j);
   const y=B.filter(x=>x>=0).length; F+=y;FF+=y*y;
   for(let i=0;i<X;i++){
    single[i]+=+(B[i]>=0);prev[i]+=+(B[i]>=-1);
    if(B[i]>=0)for(let j=i+1;j<X;j++)co[i][j]+=+(B[j]>=0);
   }
  }
  let varNum=BigInt(FF)*BigInt(P)-BigInt(F)**2n;
  let deficit=BigInt(F)*BigInt(P)-varNum;
  const P2=BigInt(P)**2n, mass=single.reduce((a,b)=>a+BigInt(b)**2n,0n);
  const sumP2=la.reduce((s,a)=>s+BigInt(P/a)**2n,0n);
  const Tsum=prev.reduce((s,b)=>s+BigInt(b),0n);
  if(deficit*P2>mass*P2+Tsum**2n*sumP2||deficit<0n) throw Error('conditional variance');
  for(let i=0;i<X;i++)for(let j=i+1;j<X;j++){
   const cov=BigInt(single[i])*BigInt(single[j])-BigInt(P)*BigInt(co[i][j]);
   if(cov<0n||cov*P2>BigInt(prev[i])*BigInt(prev[j])*sumP2)throw Error('pair');
   pairs++;
  }
  tail.push(F);windows++;
 }
 if(new Set(tail).size>1)mixtures++;
}
console.log(windows,pairs,mixtures);
```
