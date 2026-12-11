# Erdős #50: fixed-scale information tails in the original totient law

**PROVED for the classical totient distribution; [Erdős #50](https://conjectures.io/problems/erdos50-erdos-50) remains OPEN.** Let \(Z=\sum_p B_p\log(p/(p-1))\), with independent \(B_p\sim{\rm Bernoulli}(1/p)\). This is the logarithmic limit of the ordinary totient ratio over the integers, not an accelerated-activation model. Let \(\mu=\mathcal L(Z)\), let \(I_T(z)\) be the half-open grid cell of width \(e^{-T}\) containing \(z\), and let
\[
 L_T=-T^{-1}\log\mu(I_T(Z)).
\]
For **every fixed positive-probability event \(E\)** on the prime coordinates and for \(0<x\le1/2\),
\[
 \liminf_{T\to\infty}\Pr(L_T<x\mid E)\ \ge\ -e^{-\gamma_{\!E}}\log(1-x). \tag{1}
\]
At the other end, for \(0<\varepsilon\le1/10\) and \(K=\lceil\log_2(8/\varepsilon)\rceil+1\),
\[
 \liminf_{T\to\infty}\Pr(L_T>1-\varepsilon\mid E)
       \ \ge\ (\varepsilon/64)^K. \tag{2}
\]
These also hold when the cell density in \(L_T\) is computed in the conditional law \(\mathcal L(Z\mid E)\). In particular the finite-scale mass exponent cannot converge in probability even along a deterministic sequence of scales tending to zero, including on any such fixed positive-mass restriction. This concerns the law of the cell exponent, not the convergence of its mean. It does not exclude positive finite derivatives at individual exceptional points.

The coding functional below is the adaptive upper-entropy functional of [Sehrawat, Lemmas 5.19–5.20](https://arxiv.org/pdf/2603.11196v18#page=98); his sharper mean bounds are not being claimed anew. The new output here is a **distributional domination stable under positive-probability restriction**, an explicit part of the coding functional's distribution, and a quantitative high-information obstruction at every sufficiently fine scale. The low-information bound for fixed signed linear combinations of independent copies is also given below.

## 1. A reference code bounds actual cell probabilities in probability

More generally, let \(Z\) be a sum of \(\kappa\) independent copies with fixed nonzero coefficients (either sign), \(\kappa\) a positive integer. For finitely many cutoffs \(0<\theta\le1\), encode the coordinates at primes \(p\le e^{\theta T}\) exactly, with their product probabilities, and write \(A_T(\theta)\) for the resulting prefix self-information. Specify also the next normalized log-prime \(u_T(\theta)=\log p/T\) after \(\theta\) at which any copy has an activation, capped at 1 when none occurs before \(e^T\). Use its value rounded down on a fixed mesh of width \(\zeta\), so the number of tags is finite. For \(\theta=1\) take \(u_T(1)=1\).

To see the code in terms of a genuine reference probability on integer grid cells, also specify the total number \(K_T\) of activations through \(e^T\) and the signed grid index of the remaining tail beyond \(e^T\). Put on each count/index a fixed probability proportional to \((1+|j|)^{-2}\). Given the tags and encoded prefix, the unencoded finite-prime contribution has magnitude at most \(C K_T e^{-uT}\), where \(u\) is the rounded-down tag. The specified remote-tail index gives one additional grid-width uncertainty. Choose uniformly among the possible output cells in this enclosing interval, using that interval rather than any assumed injectivity of prime sums. The resulting reference distribution \(Q_T\) on cells may mix all cutoff and mesh tags uniformly. Along each realization, its code cost satisfies
\[
 -\log Q_T(I_T(Z))
 \ \le\ \min_\theta\{A_T(\theta)+(1-u_T(\theta))T\}
              +\zeta T+o_{\Pr}(T).
\]
Indeed the interval has \(O((1+K_T)e^{(1-u)T})\) cells, \(\mathbb E K_T=O(\log T)\), and the remote tail has \(\mathbb E|{\rm tail}|/e^{-T}=O(1)\) by summing \(p^{-2}\) even over all integers past \(e^T\). These bounds also make the tag overhead \(o_{\Pr}(T)\) under every fixed \(E\).

For any true cell law \(\nu\), the event that its cell mass is less than \(e^{-\rho T}\) times that of \(Q_T\) has \(\nu\)-probability at most \(e^{-\rho T}\), by summing over cells. Apply this under \(\nu=\mu_E\), the conditional law. Moreover \(\mu_E(I)\le\mu(I)/\Pr(E)\), and under \(\mu_E\) the probability that \(\mu_E(I)< e^{-\rho T}\mu(I)\) is also at most \(e^{-\rho T}\). Thus either the conditional or unconditional cell mass can be used in the normalized probability estimates.

## 2. The Poisson limit and its exact low-cost tail

By reciprocal-prime Mertens and rare-event products, the marked values \(\log p/T\) of activated coordinates on any compact subinterval of \((0,1]\) converge to a Poisson process \(\Pi_\kappa\) with intensity \(\kappa\,du/u\). Below a cutoff \(\beta>0\), the expected sum of the normalized log-primes is \(O_\kappa(\beta)+o(1)\). The normalized prefix information is the sum of the activated normalized log-primes up to the cutoff, plus \(o_{\Pr}(1)\): its absent-coordinate normalizer is \(O(\log T)\) before normalization and replacing \(\log(p-1)\) by \(\log p\) is negligible. These joint limits for finitely many cutoffs are **stable under every fixed \(E\)**. For a finite-coordinate event they follow by independence, since fixed primes move to zero on the normalized axis; for arbitrary \(E\), approximate it in probability by such an event and use the same small-scale bound. The coefficients of the copies do not affect these normalized combinatorial costs.

Write \(S(t)=\sum_{u\in\Pi_\kappa,\ u\le t}u\), and \(U(t)\) for the next point, capped at 1. Let
\[
 V_\kappa=\inf_{0<t\le1}\{S(t)+1-U(t)\}.
\]
The finite-cutoff code implies stochastic domination by \(V_\kappa\) in the limit, in the following precise one-sided sense: at continuity points \(x\) of its CDF,
\[
 \liminf_{T\to\infty}\Pr(L_T<x\mid E)\ \ge\ \Pr(V_\kappa\le x).
\]
Use the probability comparison with \(Q_T\), send \(\zeta,\rho\downarrow0\) and refine a finite grid of cutoffs, including 1. Dense cutoffs attain the infimum: the cost before any jump can be tested from within the preceding open interarrival interval, and 1 tests the full prefix. This is the same functional as \(1-\sup_{0\le t\le1}(t-S(t))\), whose expectation is the known adaptive coding constant. The assertion here does not identify the actual grid exponent with this comparison random variable.

The lower half of the comparison CDF has a simple exact form:
\[
 \Pr(V_\kappa\le x)
  =\frac{e^{-\kappa\gamma_{\!E}}}{\Gamma(\kappa)}
       \int_0^x \frac{v^{\kappa-1}}{1-v}\,dv,\qquad 0<x\le\tfrac12. \tag{3}
\]
Let \(U\) be the largest Poisson point, distributed as \(\Pr(U\le u)=u^\kappa\). The points below \(U\), rescaled by \(U\), are an independent copy of the process. If \(S',V'\) denote its total and comparison cost, splitting before and after the largest point gives
\[
 S(1)=U(1+S'),\qquad V_\kappa=\min\{U(1+S'),\,1-U+UV'\}.
\]
In the first event \(U(1+S')\le x\) one must have \(U\le x\); in the second \(1-U+UV'\le x\) one must have \(U\ge1-x\). For \(x\le1/2\) they are disjoint up to null sets.

The total \(S(1)\) has the generalized Dickman law (see [Arratia–Barbour–Tavaré](https://www.columbia.edu/cu/simontavare/STpapers-pdf/ABT99a.pdf)). In fact the same recursion gives \(\Pr(S(1)\le x)=c_\kappa x^\kappa\) on \(0<x\le1\). Its Poisson Laplace transform is \(\exp[-\kappa\int_0^s (1-e^{-z})dz/z]\sim e^{-\kappa\gamma_{\!E}}s^{-\kappa}\), so \(c_\kappa=e^{-\kappa\gamma_{\!E}}/\Gamma(1+\kappa)\). Therefore the comparison CDF \(F(x)\) satisfies on the lower half
\[
 F(x)=c_\kappa x^\kappa
       +\int_0^x\left[1-\left(\frac{1-x}{1-v}\right)^\kappa\right]\,dF(v).
\]
This formula first gives continuity, and differentiating gives \(F'=c_\kappa\kappa x^{\kappa-1}+\kappa(1-x)^{\kappa-1}J(x)\), with \(J(x)=\int_0^x(1-v)^{-\kappa}dF(v)\). The integrating factor \((1-x)^\kappa\) yields \(J(x)=c_\kappa x^\kappa/(1-x)^\kappa\) and \(F'=c_\kappa\kappa x^{\kappa-1}/(1-x)\). This proves (3) and (1). For \(\kappa=1\), the event after the largest mark contributes at exact order \(x^2\); retaining just the full-prefix Dickman lower tail misses that improvement.

## 3. A positive high-information fraction at each fine scale

This uses the separated singleton-band idea of [Hadamard's packing proof](hadamard_erdos50_prime_activation_packing_one_20261211.md), but keeps a quantitative positive fraction at each scale of the original rate. Put \(\tau=\varepsilon/32\), \(\beta_1=(1-\tau)/2\), \(\beta_{j+1}=(1-2\tau)\beta_j/2\), and \(\alpha_j=(1-\tau)\beta_j\). These give \(\alpha_j>2\beta_{j+1}\), \(2\beta_1<1\), and \(\sum_{j=1}^K\alpha_j>1-\varepsilon/2\) by summing the geometric series. In each of the disjoint bands \([e^{\alpha_j T},e^{\beta_j T}]\) require exactly one activated prime in the first copy. The success probability tends to the \(K\)-th power of \((1-\tau)\log(1/(1-\tau))\ge\tau/2\), also conditional on any fixed \(E\), by the same finite-coordinate approximation.

In the unconditioned law, freeze the rest of the variables and condition on these singleton events. Each chosen prime has maximal conditional probability \(O_\varepsilon(e^{-\alpha_j T})\), by the Bernoulli odds. The chosen prime labels remain independent. Any two tuples of labels separate by more than \(e^{-T}\), eventually: at the smallest-prime band where they differ, the difference of two distinct jumps is \(\gg e^{-2\beta_j T}\) by the derivative of \(\log(p/(p-1))\). Later, larger-prime jumps have total difference \(O(K e^{-\alpha_{j-1}T})\) when \(j>1\), strictly smaller in order; when \(j=1\) there is no such remainder. A fixed nonzero coefficient on the first copy scales both bounds by the same factor. Thus every grid cell under the successful conditional law has mass \(O_\varepsilon(e^{-T\sum\alpha_j})\).

There are at most \(e^{(1-\varepsilon)T}\) cells of mass at least \(e^{-(1-\varepsilon)T}\) in either \(\mu\) or \(\mu_E\). Their total mass jointly with band success tends to zero even after conditioning on \(E\), by bounding the unrestricted probability and dividing by \(\Pr(E)\). This proves (2). Now (1) and (2) rule out convergence in probability to even a random limit along any deterministic fine subsequence: if a putative limit has positive probability of being \(\le1/2\), condition on that event and use (2); otherwise condition on the whole event of being \(>1/2\) and use (1) at, for example, \(x=1/4\). The same argument applies within any initial restriction \(E\).

**Boundary.** All stability is for a fixed positive-probability event, not for conditioning on a shrinking ball centered at a specified point. A positive finite derivative in #50 is a statement about just such a shrinking family at one point; these results supply no uniform conditioning estimate for it.

## Exact algebra checks

The replay verifies the rational series recurrence for \((1-x)F'(x)=c_\kappa\kappa x^{\kappa-1}\) at 392 coefficients and 819 strict exponent separations in the finite band construction. It does not simulate the fine-scale totient law.

~~~js
(function(){
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);const g=gcd(a,b);return [a/g,b/g];};
const add=([a,b],[c,d])=>q(a*d+b*c,b*d);
const sub=([a,b],[c,d])=>q(a*d-b*c,b*d);
const mul=([a,b],[c,d])=>q(a*c,b*d);
const gt=([a,b],[c,d])=>a*d>c*b;
const eq=([a,b],[c,d])=>a===c&&b===d;
let power=0,bands=0;
for(let k=1;k<=8;k++)for(let n=0;n<=48;n++){
 const coef=j=>j>=k?q(k,j):q(0);
 const lhs=sub(mul(q(n+1),coef(n+1)),mul(q(n),coef(n)));
 if(!eq(lhs,n===k-1?q(k):q(0)))throw Error("series");
 power++;
}
for(let k=1;k<=100;k++){
 const eps=q(k,1000),tau=mul(q(1,32),eps),e=sub(q(1),tau),r=mul(q(1,2),sub(q(1),mul(q(2),tau)));
 let b=mul(q(1,2),e),s=q(0),j=0;
 while(!gt(mul(q(2n**BigInt(j)),eps),q(8))&&j<30){
  const a=mul(e,b),next=mul(r,b);
  if(!gt(a,mul(q(2),next)))throw Error("separation");
  s=add(s,a);b=next;j++;
 }
 if(!gt(s,sub(q(1),mul(q(1,2),eps))))throw Error("coverage");
 bands+=j;
}
if([power,bands].join()!=="392,819")throw Error("counts");
})();
~~~
