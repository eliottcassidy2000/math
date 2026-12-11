# The integer sample cuts the critical prime-contact packet by an exact floor

The [sparse-subset transfer](ramanujan_erdos50_critical_contact_arithmetic_transfer_20261211.md) preserves the independent theta factor on actual integers given a small margin above the necessary sample size. Using **exact** panel patterns instead of subset variation gives the sharper scale. The sampled-integer law is a truncated discrete Gaussian contact packet, with a finite-multiple rounding transition on the last feasible count.

Put \(L=\log\log y\), \(x\sim\kappa L^2\) with \(\kappa>0\), \(t\) and \(M\) the [independent saddle](kaczynski_erdos50_critical_tail_prefactor_and_full_simplex_marks_20261211.md):
\[
  \epsilon\int_{1/2}^1e^{tz}\,dz=x,\qquad
  M=\epsilon\int_{1/2}^1 e^{tz}\,\frac{dz}{z},\qquad
  \epsilon=(\log y)^{-1}.
\]
Write \(\pi_j=\exp(-(j-M)^2/(2\kappa))/\sum_{\ell\in\mathbf Z}\exp(-(\ell-M)^2/(2\kappa))\). These weights retain the actual fractional phase of \(M\). If
\[
                   \log N/\log y-M\longrightarrow+\infty,
\]
the relative tail and conditional panel comparison hold, without the earlier \(x\log L/L\) margin.

For the critical smaller sample let \(m=\lfloor\log N/\log y\rfloor\) with \(|m-M|=O(1)\), and \(q=m-x\). The independent tail mass at all counts below \(m\) transfers essentially intact; counts above \(m\) are absent on integers. At count \(m\), the retention factor depends on
\[
       \Delta=\log N-m\log y-q-\kappa .
\]
If \(\Delta\to d\in\mathbf R\) and \(e^d\) is not a positive integer, the retention factor is
\[
                    R(d)=e^{-d}\lfloor e^d\rfloor .
\]
It is 0 when \(\Delta\to-\infty\), and 1 when \(\Delta\to+\infty\). In each of these cases the ratio of integer to independent exceedance probabilities is
\[
                    \sum_{j<m}\pi_j+R\,\pi_m+o(1).
\]
The conditional count law follows by renormalizing the same truncated weights. The cutoff is in the logarithm of the **sample size**, not in the threshold of the independent model.

## Exact-panel comparison

Use \(\mathcal P=\{p:y<p\le yL^7\}\) and \(\lambda=\sum_{p\in\mathcal P}1/p=o(1)\). For a specified *exact* activated subset \(A\) in this panel put \(P_A=\prod_{p\in A}p\). Independently its probability is \((1+O(\lambda))/P_A\) uniformly in \(A\). For uniform integers from \(1\) to \(N\), start with the probability \(\lfloor N/P_A\rfloor/N\) of divisibility by \(P_A\). Excluding any unwanted prime costs at most \(\sum_{p\in\mathcal P\setminus A}1/(pP_A)\). Consequently for every \(A\),
\[
 \Pr_{\rm int}(A)
   =\Pr_{\rm ind}(A)
       \left[\frac{\lfloor N/P_A\rfloor}{N/P_A}+O(\lambda)\right].
 \tag{1}
\]
This absolute error inside the brackets is uniform even when the displayed weight is zero. Thus an arbitrary *rare panel event* is obtained from the independent panel law by a bounded retention weight and a uniform relative-to-independent error \(O(\lambda)\). There is no need for an asymptotic over the full CRT modulus.

To apply (1) to the late-tail exceedance, remove the portion \(p>yL^7\). In both models its probability of exceeding \(L^{-2}\) is \(\exp(-A L^3+o(1))\) for any fixed \(A>\kappa\), by the exponential bound of the [earlier transfer](ramanujan_erdos50_critical_contact_arithmetic_transfer_20261211.md) (for \(\log N/\log y=O(L^2)\) the discarded sum is also deterministically \(O(L^{-5})\) on integers). The independent threshold band of width \(2L^{-2}\) is negligible relatively by the saddle theorem. Equation (1) bounds its integer counterpart by \(1+O(\lambda)\) times its independent panel mass. We can therefore replace exceedance by its panel version, in both tail and marked probabilities.

The independent packet theorem says the typical count is \(M+O_P(1)\), and with conditional probability \(1-o(1)\) all panel contacts have scaled jumps above \(1/2\). A count \(j\) at least one fixed unit below \(\log N/\log y\) satisfies \(P_A\le(yL^7)^j=o(N)\) uniformly for \(j=O(L^2)\); a count above \(\log N/\log y\) has \(P_A>N\). This proves the assertions away from the last count, including full conditional panel transfer when \(\log N/\log y-M\to+\infty\).

The condition for full transfer is also necessary. If \(\log N/\log y-M\) does not tend to \(+\infty\), a subsequence has this difference bounded above. On that subsequence the impossible counts omit a positive mass of the independent Gaussian packet, uniformly in its fractional phase. The pointwise weight in (1) never exceeds 1, so no remaining count can compensate at leading order. [Heraclitus's concurrent transport proof](heraclitus_erdos50_arithmetic_packing_edge_floors_20261211.md) independently gets the sharp packing threshold and the non-wall floor; the finer Gaussian-minus-exponential wall below retains the product fluctuations that the non-wall limit discards.

## The last packet and its rounding walls

Given exceedance and the typical count \(m\), use the independent uniform deficit simplex (with rounded prime marks). Its total deficit is \(q-o_P(1)\), and its sum of squared deficits is \(2q^2/m+o_P(1)\), with \(q^2/m\to\kappa\). If \(d_i=1-y\log(p_i/(p_i-1))\), then
\[
 \log(P_A/y^m)
  =-\sum_i\log(1-d_i)+o_P(1)
  =q+q^2/m+o_P(1)
  =q+\kappa+o_P(1).
\]
The first error is \(O(m/y)\) for the high contacts; the simplex moments control the cubic Taylor remainder. This gives the floor rule for all stated non-wall limits of \(\Delta\).

There is an explicit finer law **at** a positive integer wall \(j_0\). Define \(D_*=q+q^2/m+2q^3/m^2\). If
\[
   \log N-m\log y=D_*+\log j_0+\frac{v+o(1)}t
\]
with \(v\) fixed, the retention in the last count tends to
\[
      1-\frac{1}{j_0}\Pr\{\sqrt{\kappa}\,Z-E>v\},
      \qquad Z\sim N(0,1),\quad E\sim{\rm Exp}(1)\text{ independent}.
      \tag{2}
\]
To see this, represent the uniform simplex by deficits \(qE_i/\sum_{\ell=0}^m E_\ell\) for independent unit exponentials. Its scaled slack tends to \(E_0\), and \(t\) times the centered half-square sum tends to \(\sqrt\kappa Z\), independently of \(E_0\). The delta-method influence variable for the half-square sum is \(E_i^2-4E_i+2\) (variance 4); the scale multiplier is \(tq^2/(2m^{3/2})\to\sqrt\kappa/2\). The cubic term satisfies \(t(\sum_i d_i^3/3-2q^3/m^2)=o_P(1)\), by the law of large numbers for \(E_i^3\) and boundedness of \(tq^3/m^2\). The fourth-order Taylor contribution is \(o_P(1/t)\) by simplex moments. The rounding mesh in the independent marked theorem is much finer than \(1/(mt)\), so it does not change the limit. Thus
\[
        t(\log(P_A/y^m)-D_*)\ \Rightarrow\ \sqrt\kappa Z-E_0.
\]
At this scale \(\lfloor N/P_A\rfloor\) is \(j_0\) or \(j_0-1\), and the denominator tends in probability to \(j_0\). The limiting variable has no atom, so averaging the bounded floor weight proves (2). In contrast to a purely smooth exponential tilt, the arithmetic wall keeps the exact number of multiples of the chosen prime product.

These are statements about a finite interval of ordinary integers and their **late** prime contribution to \(\log(n/\varphi(n))\). Neither the full totient derivative nor independence after including the small primes is asserted. The replay independently checks the elementary floor/exclusion bounds in (1).

```js
const primes=[3,5,7,11,13],L=1<<primes.length;
let ct=0;
for(let N=1;N<260;N++){
 const C=Array(L).fill(0);
 for(let n=1;n<=N;n++){let S=0;for(let i=0;i<primes.length;i++)if(n%primes[i]===0)S|=1<<i;C[S]++;}
 for(let S=0;S<L;S++){
  let p=1;for(let i=0;i<primes.length;i++)if(S>>i&1)p*=primes[i];
  const up=Math.floor(N/p);
  let err=0;for(let i=0;i<primes.length;i++)if(!(S>>i&1))err+=Math.floor(N/(p*primes[i]));
  if(C[S]>up||C[S]<up-err)throw Error({N,S});ct++;
 }
}
console.log(ct,'exact floor-retention and exclusion bounds checked');
```
