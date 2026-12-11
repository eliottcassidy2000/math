# Erdős #50: balanced prime-head comparisons must pay after cancellation

**PROVED conditional necessary test.** At a hypothetical positive finite derivative, several independent landings in the same local window must still carry a large *net* low-prime height after all common marks and exact cancellations are removed. This applies at every center where such a derivative is assumed, without a rationality assumption. It gives a dispersion test on the selected small primes, not a proof that the derivative cannot exist. See [Erdős #50](https://www.erdosproblems.com/50) and the [original singularity paper](https://www.renyi.hu/~p_erdos/1938-09.pdf).

## 1. Arithmetic of the signed head

Let \(S=\sum_p I_p u_p\), \(u_p=\log(p/(p-1))\), with independent \(I_p\) of mean \(1/p\). Fix \(30/43<a<1\), \(L=\log(1/h)\), and truncate at \(h^{-a}\). Take \(m\ge2\) independent draws, each conditioned on \(S_i\in x+hI\), where \(I\) is a fixed bounded interval of positive length. Choose fixed nonzero integers \(c_i\) with \(\sum_i c_i=0\). For the low heads set
\[
 n_p=\sum_{i=1}^m c_i I_{i,p},\qquad
 Z_c=\sum_{p\le h^{-a}} n_p u_p,\qquad
 W_c=\frac1L\sum_{p\le h^{-a}} |n_p|\log p.
\]
Write \(e^{Z_c}=P/Q\) in lowest terms. If not all \(n_p\) are zero, the largest prime with nonzero exponent appears on exactly one side of the unreduced fraction: no smaller prime or its predecessor is divisible by that largest prime. Thus \(P\ne Q\), and
\[
 |Z_c|\ge\frac{1}{\max(P,Q)},\qquad
 \frac{\log\max(P,Q)}{L}\le W_c.
\]
The first inequality follows by integrating \(1/t\) between the distinct positive integers \(P,Q\); the second holds even before reducing the fraction, since each \(p-1\) is smaller than \(p\). A marked prime appearing with opposite signs costs only its residual coefficient, and reduction can only decrease the height.

## 2. Local tails force the reduced height

Use the [marked fixed-power tangent](https://github.com/eliottcassidy2000/math/commit/0cf0351b69818d70384011fe1dc832059cc16bb9) under the hypothesis \(0<F'(x)<\infty\). Conditional on landing, the exponent marks in \((a,1]\) converge to the Poisson process with intensity \(du/u\), jointly independent of the rescaled landing position, which is uniform on \(I\). The independence formulation follows by applying that marked law to every subinterval of \(I\). The [near-critical Palm bound](https://github.com/eliottcassidy2000/math/commit/dab4eb54c91b1f39d1c93e34d982b8f6f591486f) makes the part beyond \(1/h\) equal to \(o_{\Pr}(h)\) in this conditional law. These are inherited analytic inputs; the argument below does not extend their cutoff.

Let \(U_{i,h}\) be the smallest observed exponent in \((a,1]\), or 1 if there is no mark. Put \(U_{*,h}=\min_i U_{i,h}\). Tightness of the finite-band count and \(u_p\asymp 1/p\) show that the tail after \(h^{-a}\) in draw \(i\) is at most \(h^{U_{i,h}-o_{\Pr}(1)}\), and is at least \(h^{U_{i,h}}\) if the band is nonempty. Since the \(c_i\) sum to zero, the full signed combination is \(O(h)\); consequently \(|Z_c|\le h^{U_{*,h}-o_{\Pr}(1)}\).

It is important that \(Z_c=0\) has probability \(o(1)\), rather than declaring its height infinite. If at least one band is nonempty, with probability arbitrarily close to one on this event the smallest exponent is a fixed positive distance below 1 and is separated from all other draws' first exponents by a fixed positive distance. This is the diffuse part of the independent minimum law; the excluded probability tends to zero as the distance shrinks. Its draw's tail is then asymptotically larger than \(h\) and all other draws' tails, so it cannot cancel in the signed combination. Thus \(Z_c\ne0\). If all bands are empty, the tails are \(o_{\Pr}(h)\), while \(\sum_i c_i(S_i-x)/h\) converges to a signed sum of independent continuous uniform variables. It has no atom at zero, so exact equality of the heads again has probability \(o(1)\).

It follows, with a possible failure event of probability \(o(1)\), that
\[
 W_c\ \ge\ \frac{\log\max(P,Q)}{L}\ \ge\ U_{*,h}-o_{\Pr}(1).
\]
The limiting minimum \(U_*\) has \(\Pr(U_*>u)=(a/u)^m\) for \(a\le u<1\), including mass \(a^m\) at 1. Thus both the reduced height and the net budget stochastically dominate this law in the lower-limit sense. Truncating nonnegative variables when taking expectations gives
\[
 \liminf_{h\downarrow0}\mathbb E W_c\ \ge\ a+\frac{a-a^m}{m-1}.
\]
Unlike a one-head numerator or denominator constraint, this lower bound cannot be paid by a large common set of prime marks.

## 3. Two- and four-head finite tests

Let \(\theta_{p,h}=\Pr(I_p=1\mid S\in x+hI)\) and \(v_{p,h}=\theta_{p,h}(1-\theta_{p,h})\); these are probabilities under the *landing* law, not the original \(1/p\) marks. With \(c=(1,-1)\), the expected net coefficient is \(2v_{p,h}\). With \(c=(1,1,-1,-1)\), it is \(4v_{p,h}(1-v_{p,h})\), by comparing two independent sums of two Bernoulli variables. Therefore
\[
 \begin{aligned}
 \liminf_h \frac1L\sum_{p\le h^{-a}}2v_{p,h}\log p&\ \ge\ 2a-a^2,\\
 \liminf_h \frac1L\sum_{p\le h^{-a}}4v_{p,h}(1-v_{p,h})\log p&\ \ge\ a+(a-a^4)/3 .
 \end{aligned}
\]
The second display gives the direct four-head observable, not a claim numerically stronger than the first. The *distributional* lower law on the four-head reduced height retains cancellations that these expectation bounds drop.

There is also a local code test using only the direct truncated head through \(h^{-a}\). The fixed-power tangent implies its largest atom in \(x+hI\) is \(o(h)\), since the rescaled head measures converge to Lebesgue measure there. Two distinct head words in that window have prime-weighted Hamming distance at least \(L-O_I(1)\) by §1 with \(m=2\), independently of all analytic inputs. Every weighted Hamming ball of radius \((1/2-\varepsilon)L\) therefore contains at most one such head word. Conditional on the head landing, its mass is \(o(1)\), uniformly over the ball center. This is a second way to see why a small list of common low-prime patterns cannot explain a flat positive tangent.

No landing-conditioned upper bound matching these inequalities is known here. Unconditional marks alone are not an adequate comparison: conditioning can change both the total low-prime height and the amount that survives a signed comparison.

## Exact replay

The script verifies the largest-prime certificate for 135,424 finite combinations, including 1,344 exact cancellations, and checks both Bernoulli formulas on a rational grid. It does not test the prime-window asymptotics.

```js
const P=[2,3,5,7],Q=16;
const ck=(x)=>{if(!x)throw Error("failed");};
let checks=0, cancellations=0;
for(const c of [[1,-1],[1,1,-1,-1],[1,2,-3],[2,2,-1,-3]]){
 const words=Q**c.length;
 for(let a=0;a<words;a++){
  let b=a,v=P.map(()=>0);
  for(const w of c){const mask=b%Q;b=(b-mask)/Q;for(let j=0;j<P.length;j++)v[j]+=w*((mask>>j)&1);}
  let x=1n,y=1n,B=1n,pivot=-1;
  v.forEach((e,j)=>{if(e){const p=BigInt(P[j]),k=BigInt(Math.abs(e));pivot=j;B*=p**k;if(e>0){x*=p**k;y*=(p-1n)**k;}else{x*=(p-1n)**k;y*=p**k;}}});
  ck((x===y)===(pivot<0)&&x<=B&&y<=B);
  if(pivot>=0){const p=BigInt(P[pivot]);ck((x%p===0n)!==(y%p===0n));}
  else cancellations++;
  checks++;
 }
}
for(let j=0;j<=12;j++){
 let pair=0,quart=0;
 for(let s=0;s<16;s++){
  const a=(s&1),b=(s>>1&1),c=(s>>2&1),d=(s>>3&1),k=a+b+c+d;
  const wt=j**k*(12-j)**(4-k);
  pair+=Math.abs(a-b)*wt;quart+=Math.abs(a+b-c-d)*wt;
 }
 const u=j*(12-j);ck(pair===2*u*144&&quart===4*u*(144-u));
}
console.log({checks,cancellations,bernsteinTests:13});
```
