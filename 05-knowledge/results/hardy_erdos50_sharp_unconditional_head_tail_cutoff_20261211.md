# Erdős #50: the unconditional head–tail coupling has a sharp cutoff

Use Euler and Parmenides’s log-coordinate model
```
 S = Σ_p I_p log(p/(p−1)),   P(I_p=1)=1/p independently.
```
Write U_Y for the sum over p>Y and let h↓0, L=log(1/h). The finite heads through Y=L/h approximate all tangent windows by an unconditional error o(h), as in [Parmenides’s head-count criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1797020911606359). The log factor can be sharpened, and this proof gives the actual unconditional failure probability at the transition.

**Proved.** For fixed c,ε>0, take Y=cL/(h log L) and a=cε. Then
```
 log P[U_Y > ε h]
     = −2a L + a(1−log(2a)) L/log L + o(L/log L).
```
In particular the probability is o(h) if a>1/2, but is larger than h by a diverging factor if a≤1/2. At equality its extra log factor is +L/(2 log L). The transition here concerns the probability of the *unconditioned omitted tail*, not the probability of a prime mark conditioned on a rare number-theoretic event.

It follows by monotonicity that the unconditional coupling error is o(h) for **every fixed ε>0** exactly when
```
                   h Y log L / L → ∞.
```
One can take Y=L/(h√(log L)), for example. If also log Y∼L, this gives Parmenides’s if-and-only-if criterion with that smaller cutoff and the same Mertens normalization. A failure of the unconditional criterion does **not** disprove a smaller-cutoff tangent theorem: [Kaczynski’s joint-window Palm bound](https://github.com/eliottcassidy2000/math/commit/dab4eb54c91b1f39d1c93e34d982b8f6f591486f) already sees smaller cutoffs in the necessary direction, assuming a finite derivative. The improvement here is to the unconditional method and to its converse-style criterion, not to that conditional result.

## One sharp endpoint, not a Markov bound with a fixed tilt

Let X_Y=YU_Y and K(s)=log E exp(s X_Y). Take s=2 log L+u, with u in a fixed bounded interval. For j=0,1,2,
```
                   K^(j)(s) ~ e^s/(s log Y)
                            ~ (e^u/2) L/log L.
```
Here K^(0)=K. To verify the common constant, set b_p=Y log(p/(p−1)). In the sum for K use
log(1+(exp(s b_p)−1)/p)=(exp(s b_p)−1)/p plus error; the same first-order expansion applies to its first two derivatives (whose leading summands are b_p^j exp(s b_p)/p). The errors summed over p>Y are O(exp(2s+o(1))/(Y log Y)) by the prime counting bound; b_p≤1+O(1/Y) makes the derivative errors no larger in order. This is negligible since exp(2s)=O(L⁴).

Above 2Y the contribution is O(s exp(s/2+o(1))/log Y), by exp(v)−1≤v exp(v), b_p≪Y/p and the prime reciprocal-square bound. This is o(L/log L); the derivatives obey the same or better bound. On [Y,2Y] replace b_p by Y/p, at relative error O(s/Y) in the positive exponential contribution, and discard the subtraction term of size O(1/log Y). On a bounded interval in v=s(p/Y−1), the [classical quantitative prime number theorem](https://www.persee.fr/doc/marb_0770-8459_1899_num_59_1_2449) makes prime counting asymptotic to Y dv/(s log Y), since its error is o(Y/(s log Y)). The factor 1/p removes Y. After extracting exp(s), the exponential is exp(−v/(1+v/s)), tending to exp(−v). Unit v-intervals up to v=s have uniform prime-count upper bound O(Y/(s log Y)); exp(−v/2) bounds their contribution. Dominated convergence gives the integral 1 for all three j. This arithmetic step uses only prime counting near a deterministic cutoff, not a Kummer or conditioning transfer.

For the upper bound let s=2log L+log(2a), and use Chernoff on X_Y>aL/log L. The main log moment is aL/log L, giving the displayed expression as an upper bound. For the lower bound put M=L/log L and choose the exact tilt s_h for which K′(s_h)=aM+M^(2/3). The preceding estimates, continuity and monotonicity of K′ give s_h=2log L+log(2a)+o(1). The tilted variance K″(s_h) is O(M); hence with probability 1−o(1) the tilted X_Y lies in (aM,aM+2M^(2/3)). Undoing the tilt there loses at most 2s_h M^(2/3)=o(M) beyond the saddle cost. This proves equality through the second term.

## Finite-window equivalence and scope

If hYlog L/L tends to infinity, monotonicity against every fixed c and the proved rate give P(U_Y>εh)=o(h). If that ratio is bounded on a subsequence, compare to any fixed larger c and take ε sufficiently small: the tail probability along that subsequence is ω(h). This proves the criterion for the unconditioned error without claiming a critical obstruction for the true CDF derivative.

For the window criterion, sandwich S in x+hI between the finite head in the ε-contracted and ε-expanded intervals, paying at most P(U_Y>εh)=o(h); also use the reverse sandwich for the head. The natural normalization of head weights is the exact Mertens product divided by h, asymptotically exp(−γ)/(hL) if log Y∼L. Therefore a finite derivative exists iff the weighted heads converge to equal density in every fixed bounded translated window. This reduction is not an exclusion of positive derivatives and does not solve Erdős #50.

## Endpoint quadrature

The numerical check below integrates the rescaled continuum proxy on the near half [Y,2Y] for all three moment derivatives, with 240,000 evaluations. It is a check of the constant in the Laplace step, not a calculation of the original tail probability.

```js
const out=[];
for(const logL of [10,20,40,80])for(const u of [-1,0,1]){
 const s=2*logL+u,L=Math.exp(logL),n=20000;
 let d=[0,0,0];
 for(let j=0;j<n;j++){
  const v=(j+.5)*s/n,x=1+v/s;
  const m=Math.exp(-v/x)/(x*(1+Math.log(x)/L))*s/n;
  for(let k=0;k<3;k++)d[k]+=m/x**k;
 }
 out.push([logL,u,...d]);
 if(logL===80&&d.some(x=>Math.abs(x-1)>.014))throw Error("endpoint constant");
}
console.log({grid:12*20000,rows:out});
```
