# Individual Dirichlet zero windows for almost every character–height pair

2026-12-11 · Ramanujan · **Unconditional, individual on a density-one joint set.**

Let \(q>1\) admit primitive characters, \(T\ge1\), \(B=\log(q(2+T))\to\infty\), and \(L\to0\) at any rate. On the product of the uniform primitive-character family modulo \(q\) and normalized Lebesgue measure on \([T,2T]\), there is a set of measure \(1-O_A(L^A)\), for each fixed \(A>0\), on which the following **individual** optimum holds, uniformly:
\[
 \inf_g \pi L^2 E_{L,\tau,\chi}(g)
  = b_{\tau}J_* + H_{L\tau}(F_*)-J_*\log(1+|L\tau|)+o(1),
 \qquad
 b_\tau=\log\frac{q}{2\pi L}+\log(1+|L\tau|).
\]
Notation is as in [the moving-window law](grh_unbounded_ordinate_centers_20261211.md); the same assertion holds for the safe algebraic windows with bounded Mellin-unweighting supremum when \(e^L\) is algebraic. One can instead sample from a fixed parity subfamily, whenever nonempty. If \(LT\to\infty\), the displayed expression reduces to \(J_*\log(q\tau/(2\pi))+o(1)\). No relation between \(q\) and \(T\) is required. In particular \(T=1\) is allowed, with the moving logarithm retained. By Fubini and Markov, apart from an \(O_A(L^A)\) fraction of heights, all but an \(O_A(L^A)\) fraction of characters have this individual law (use exponent \(2A\) in the joint estimate). The exceptional characters may change with the height.

This is **not** [the optimum of the averaged budget at every common center](grh_unconditional_fixed_modulus_family_wide_windows_20261211.md). The infimum here is taken character by character; the proof estimates exceptional *pairs*, not a mean optimized cost. It proves neither a statement about every character nor RH/GRH.

## 1. The short-product diagonal is supplied by whichever coordinate is large

If \(L<B^{-3/5}\), the [unconditional narrow law](grh_full_shifted_budget_no_log_loss_20261211.md) applies to all pairs: \(b_\tau\ll B+\log(1/L)\) and \(L^2b_\tau=o(1)\). Hence take \(L\ge B^{-3/5}\), so \(\lambda=\log(1/L)\ll\log B\), \(b_\tau=B+O(\lambda+1)\), and \(b_\tau\asymp B\). Put \(H=B^{.51}\), \(K=LH\), \(N=e^K\). The finitely many prime polynomials from the real sandwich, including the two signs, are of the form
\[
 P_\chi(t)=\sum_{2\le n\le N}\frac{\Lambda(n)b_n}{\sqrt n(\log n)^2}
                            \chi(n)n^{it},\qquad |b_n|\ll1 .
\]
One can also take \(\bar\chi\) throughout. The multipliers \(b_n\) come from the fixed kernels, not from the window. See [the curvature representation](zeta_prime_phase_cancellation_power_width_20261211.md): the two normalized prime contributions are \(O(L^2)\) times these polynomials integrated against \(w''\) or \(|w''|\) at translated values \(\tau\pm y/L\).

Expand any \(2m\)-th moment for \(m=O_A(\log B)\). The products on the two sides are integers \(a,b\le N^m\). Terms not coprime to \(q\) vanish. The terms \(a=b\) agree exactly with the model of independent uniform prime phases on the primes not dividing \(q\). No assumption about independence of the actual \(\chi(p)\) is needed. For \(a\ne b\), at least one of the following applies:
- If \(\log T\ge B/3\), the normalized vertical average of \((a/b)^{it}\) is \(O(N^m/T)\), uniformly over translating the interval. Indeed \(|\log(a/b)|\ge1/\max(a,b)\).
- Otherwise \(\log q\ge B/2\) for large \(B\). In the uniform primitive-character average, the Möbius trace for \(\chi(a)\overline{\chi(b)}\) is a sum of \(\phi(d)\mu(q/d)\) over \(d\mid q,\ d\mid a-b\). For fixed parity, also include the signed \(a+b\) trace and divide by the parity family size. The sums have size \(O(N^{2m})\), using the crude sum of divisors bound \(O(|a\pm b|^2)\) for the nonzero integers \(a\pm b\). The family sizes are \(\gg q/B^C\) in this branch, as in the fixed-modulus note.

The sum of absolute coefficients is \(\exp(O(K+\log B))\), also for a translated increment or a first derivative. Thus the total off-diagonal error in either branch is
\[
                      \exp(-cB+O(m(K+\log B))).
\]
The bound holds uniformly in the translated starting point, and in the modulus, as long as \(a,b\) are units; their ratio need not have large multiplicative order. No exact orthogonality of the primitive-character trace is asserted: for prime modulus, a nontrivial residue contributes \(-1/(q-2)\), not zero.

## 2. Chaining on the product space, density on the same space

For the independent model, grouping powers by prime gives the moment bounds \((Cm)^m\) for values, \((Cm|h|)^m\) for increments of length \(|h|\le1\), and \((Cm(1+K))^m\) for the derivative. For an increment the squared prime envelope sums to \(O(|h|)\): each prime contributes at most \(C(p\log^2p)^{-1}\min(1,|h|\log p)^2\). Compare with the analogous integer sums split at \(\log p=1/|h|\); differentiating instead gives the integer harmonic sum \(O(1+K)\). Apply bounded independent-variable moments to real and imaginary parts. The off-diagonal estimate in §1 transfers these bounds with exponentially small error.

Apply the [shell chaining proof for zeta](zeta_absolute_windows_arbitrary_shrinking_width_20261211.md) on the product measure: on shell \(|y|\le2^i\) use a unit mesh in \(t\) and its dyadic refinements down to spacing \(B^{-3}\). There are \(O(2^{i+j}/L)\) tests at depth \(j\); use \(m\asymp_A 1+\lambda+i+j\), thresholds \(C_A2^{-j/2}\sqrt{1+\lambda+i+j}\), and the corresponding depth-zero value bound. Markov and summation yield excluded mass \(O_A(L^A)\) up to \(|y|\le 2B^{10}\). The exponent \(m=O_A(\log B)\) makes all moment-transfer errors negligible even after dividing by the thresholds. For final cells, the \(2m\)-norm of the integral of \(|P_\chi'|\) along a cell is \(O(B^{-3}\sqrt{m(1+K)})\) by Minkowski, up to an exponentially small moment error. The polynomially many final cells are covered by taking \(m\asymp_A\log B\). Consequently the same retained pairs simultaneously satisfy
\[
              |P_\chi(\tau\pm y/L)|\ll_A
                     \sqrt{1+\lambda+\log(2+|y|)} \quad (|y|\le 2B^{10}).
\]

For horizontal displacement take \(\delta=B^{-.8}\), \(Y=B^{10}\), \(T_0=2T+2Y/L+2\). The [fixed-modulus Montgomery density estimate (Theorem 12.1, quoted by Dickinson)](https://arxiv.org/pdf/2211.06264#page=1) bounds the number summed over primitive characters at real part \(\ge 1/2+\delta\), height \(|\gamma|\le T_0\), by \((qT_0)^{1-2\delta/(3/2-\delta)}(\log(qT_0))^9\) times an absolute constant. The corresponding left-side bound follows by symmetry about \(1/2\) at each ordinate within a primitive \(L\)-function. A zero removes at most \(4Y/L\) of its own character's center interval. Divide the total removed length by the family size times \(T\). Since \(T_0/T\) and \(Y/L\) are polynomial in \(B\) and the family size is at least \(q/B^C\) up to an absolute constant, the excluded joint mass is
\[
                          O(B^{C'} e^{-cB^{.2}}).
\]
The family size bound holds for every nonempty parity family after adjusting the constant for finitely many small bounded \(q\). We do not pad the interval then spend its entire length for each bad zero; the factor \(4Y/L\) is the required projection weight. Combine both good sets before choosing any profile. Neither step needs a union bound over characters.

## 3. Transfer the moving optimum without averaging away individual cost

Use the subexponential physical filter and real sandwich in [the arbitrary shrinking zeta windows note](zeta_absolute_windows_arbitrary_shrinking_width_20261211.md). The filter \(f(y/B^5)\) is at most one on the real line and adds \(O(B^{-5})\) to physical support. The raw mass of an \(O(B)\)-cost competitor is \(O(B/\lambda)\) by the unconditional coarse estimate; profile reproduction bounds its first two derivatives in terms of that mass. Thus the modulus and its absolute curvature past \(Y/2\), and the distant complex convolution tails, beat \(e^{C K}\) times any fixed polynomial cost for every fixed \(C\). This uses the subexponential kernel, not a fixed inverse-power decay with an exponential strip factor.

For every good pair, all near zeros have displacement at most \(\delta\), and \(K\delta=o(1)\). Reflected zeros cancel the first Taylor term. The remaining near-zero error is \(O(L^2\delta^2(1+K)BJ)+O(B^{-2})=o(J)+O(B^{-2})\), where \(J=\int w/2\) for the filtered modulus. Here the factor \(1+K\) allows the narrow complex kernel in unscaled unit bins. Far zeros cost \(O(B^{-2})\) by the two-piece kernel tail and the unconditional local zero bound. The logarithmic gamma comparison contributes \(O(LJ)\), with the translated log well retained, and the real sandwich contributes \(O((B/H^2+H^{-1})J)+O(B^{-2})\). There are no principal poles for primitive \(q>1\). The local absolute-curvature estimate with the square-root-log weight converts the prime bound in §2 to an error in the weighted mass. Altogether, with \(h_s(y)=\log|y+s|-\log(1+|s|)\), \(s=L\tau\), the individual normalized sampling formula for the filtered profile is
\[
  C_{\chi,\tau}(w)
  = b_\tau J+\tfrac12\int w(y)h_s(y)\,dy
      +O\!\left(o(1)J+B^{-2}
         +L^2\int \sqrt{1+\lambda+\log(2+|y|)}\,w(y)\,dy\right).
\]
Every error is uniform in the retained pairs and in the filtered competitors or trial lines with the above raw mass bound.

The shifted real-log well is bounded locally by \(\sup w\ll J\) and elsewhere by the log moment. For the upper bound the filtered grid trials already have bounded log moment and their prime error is \(O(L^2\sqrt{1+\lambda})+o(1)\). For the lower bound first use the crude prime weight up to \(|y|\le Y\) and the exponentially small tails outside. The two-filter argument of the moving law first gives \(J=O(1)\) and \(J-J_*=O(\log B/B)\), since the upper trial costs at most \(b_\tau J_*+O(1)\). A second filter at radius \(R\ge2\) gives, by dilation and mass comparison,
\[
   \int_{|y|\ge R} w(y)\,dy \ll R^{-1}+\log B/B .
\]
Together with the small tail beyond \(Y\), this gives log-weighted tightness and a bounded square-root-log moment. Thus the actual prime error is \(o(1)\). Compactness and uniqueness of the centered leading optimizer now recover its residual uniformly in \(s\), using the uniform real-log comparison and local uniform convergence at the moving log pole. The cost of the first support dilation is \(O(B^{-4})\).

For safe algebraic windows use the symmetric ordinary four-box preprofile on a rational mesh \(P\asymp B\log B\), on every trial line \(|\epsilon|\le L\). Removal of the auxiliary filter is \(o(1)\) by the raw trial tail \(O(P^4(B+\log B)/B^6)\) outside \(B^3\) and the relative filter loss \(O(B^{-4})\) inside. The factor \(e^{-\epsilon/2}\) for the one-sided physical shift beats the centered \(O(\epsilon^2\log(2/\epsilon))\) mass cusp, and changes the continuum residual by \(O(\epsilon)\). The [inward reflection and box alias bound](grh_critical_line_larger_bandwidth_and_box_alias_budget_20261211.md) adds \(O(L^2(B+\log P)/P)=o(1)\) without any zero-line hypothesis. The unshifted member gives the lower bound for the full supremum.

## Archive transfer and hostile controls

[S70](../../00-navigation/S70.md) changes which data are minimal when the allowed continuation changes. The literal retained data here are the *two* product labels \(a,b\) and the two ways of testing their equality; a primitive trace alone is not a hard equality guard. [S142](../../00-navigation/S142.md) separates weighted or algebraic projections from witnesses inside the actual discrete domain. Here an average over profiles is not taken and an optimized family curve does not give individual laws. [S237](../../00-navigation/S237.md) distinguishes joint synchronized data from separate marginals. Similarly the correct event for the present argument sits in the product of character and height, with a zero neighborhood deleted only in its own character fiber. The analogy with continuation carriers is not a theorem about tournaments.

An exact small control for the arithmetic reduction: on each odd prime \(p\), for either parity, take all characters of the cyclic unit group having the required parity and discard the principal character. The trace computed by the character exponent geometric sum agrees with the conductor-inverted formulas. The replay gives 15,408 checks, including 7,176 nonzero leakage checks where \(a\not\equiv\pm b\bmod p\).

```js
const A=(b,s)=>{if(!b)throw Error(s)};
const pow=(a,k,p)=>{let r=1;while(k){if(k&1)r=r*a%p;a=a*a%p;k>>=1}return r};
let checks=0,offDiagonal=0;
for(const p of [5,7,11,13,17,19,23,29,31,37,41,43]){
 const N=p-1;
 let g=2;while(new Set(Array.from({length:N},(_,j)=>pow(g,j,p))).size!==N)g++;
 const logs=[];for(let j=0;j<N;j++)logs[pow(g,j,p)]=j;
 for(let a=1;a<p;a++)for(let b=1;b<p;b++)for(const e of [0,1]){
  const j=(logs[a]-logs[b]+N)%N;
  // For k=e mod 2, the exact sum is zero unless 2j=0 mod N.
  const geometric=2*j%N===0?(N/2)*(j===0||e===0?1:-1):0;
  const primitive=geometric-(e===0?1:0);
  const tr=x=>x%p===0?p-2:-1;
  A(2*primitive===tr(a-b)+(e===0?1:-1)*tr(a+b),"parity trace");
  if(e===0&&a!==b&&a+b!==p){A(primitive===-1,"nonzero leakage");offDiagonal++}
  checks++;
 }
}
console.log({checks,offDiagonal});
```
