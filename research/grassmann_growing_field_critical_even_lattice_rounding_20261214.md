# The growing-field precision threshold has an even-lattice correction

This refines the [growing-field Gaussian window](https://github.com/eliottcassidy2000/math/blob/2fc80d5c80f5e60060e79c432cd58b87a89a0134/research/grassmann_circuit_growing_field_first_reversal_window_20261214.md) and the [independent Poisson threshold](https://github.com/eliottcassidy2000/math/blob/86815ad80610ada762e032b76a97885277d38cc5/research/weil_grassmann_circuit_growing_field_poisson_transition_20261214.md) for the fixed two-plane Grassmann circuit. Write \(\lambda=m/q\), \(k=a-1\) at field-sized precision \(p^{fa}\), and \(j=m-k\). Set
\[
\Xi=2\lambda-\log(4m\sqrt{2\pi\lambda}),\qquad x=j-\lambda.
\]
In the critical scale \(\lambda=\frac12\log m+\frac14\log\log m+O(1)\), the ratio of the competing signed Smith magnitudes satisfies, uniformly for \(|x|\le K\sqrt\lambda\) with \(K\) fixed,
\[
\log(P_{m,k}/\mathcal D_k)=\Xi+\frac{7/24-\tfrac12(x-\tfrac12)^2}{\lambda}
+O_K\!\left(\frac{1+|x|^3}{\lambda^2}\right).
\]

**Discrete rule.** If \(\lambda\Xi\) is bounded, all additional negatives lie at bounded \(|x|\), and at an **even** integer \(j\) the read is negative exactly on the positive side, up to an \(O(1/\lambda)\) ambiguity at zero, of
\[
\lambda\Xi+\frac7{24}-\frac{(j-\lambda-\tfrac12)^2}{2}.
\]
The onset is controlled by the nearest even integer to \(\lambda+1/2\): if its distance is \(d\in[0,1]\), the threshold is \(d^2/2-7/24\) in the \(\lambda\Xi\) coordinate. Away from the boundary the rule counts every extra reversal (two per qualifying even integer). An exact-tie expansion is not asserted.

**On the nominal critical curve:** write \(L=\log m\) and \(C_*=\log 2+\tfrac14\log\pi\). The curve \(\lambda=\frac12L+\frac14\log L+C_*\) itself lies below onset: \(\lambda\Xi=-\frac18\log L-C_*/2+o(1)\to-\infty\), so there are no extra reversals there. This conclusion persists under \(o((\log L)/L)\) perturbations of that nominal curve. The real center \(\lambda_0\) solving \(\Xi=0\) is
\[
\lambda_0=\tfrac12L+\tfrac14\log L+C_*+
\frac{(\log L)/8+C_*/2}{L}+O((\log L)^2/L^2).
\]
The even-lattice threshold inside the remaining \(1/L\) window is genuinely phase-dependent as specified above.

## Derivation: retain the carry of the expectation, not just the Poisson mass

Use the exact positive coefficient expansion in the cited window proofs. Uniformly for \(|x|\le K\sqrt\lambda\), the competing magnitudes can be written
\[
P/\mathcal D=\frac{e^{2\lambda}}{m}\Pr(\mathrm{Poisson}(\lambda)=j)
\cdot \mathbf E\!\left[\frac{j(j-1)}{(j+V)(j+V-1)}\right]\left(1+O_K(\mathrm{poly}(\lambda)/q)\right),
\]
where \(V\sim\mathrm{Bin}(m-j,1/q)\). Here \(q\) grows faster than any power of \(\lambda\). To see the precision of the replacement, keep the exact coefficient \(\binom mj q^{m-j}\) from the positive expansion, divide by \(m(q-1)^m\), replace the falling factorial \(m^{\underline j}\) by \(m^j(1+O(j^2/m))\), and use \((q/(q-1))^m=e^\lambda(1+O(m/q^2))\). The removed coefficient terms in the cited proofs are exponentially small in this central range, and the difference between the exact structural correction and \(m(q-1)^m\) is \(O(\lambda/m+1/q)\) relative.

Stirling in the form with \(1/(12j)\) correction gives
\[
\log\Pr(\mathrm{Poisson}(\lambda)=j)
=-\tfrac12\log(2\pi\lambda)-\frac{(x^2+x)/2+1/12}{\lambda}
+O_K((1+|x|^3)/\lambda^2).
\]
For the expectation, use the beta integral for \(1/((j+V)(j+V-1))\). Substituting \(y=\lambda(1-t)\) gives the exact expression
\[
\frac{j(j-1)}{\lambda^2}\int_0^\lambda y(1-y/\lambda)^{j-2}(1-y/(\lambda q))^{m-j}\,dy .
\]
The last factor is \(e^{-y}\) up to an integrated \(O_K(\mathrm{poly}(\lambda)/q)\) error. On \(y\le\lambda^{1/8}\) expand the other factor as
\(e^{-y}[1-((x-2)y+y^2/2)/\lambda]\) plus a remainder whose integral against \(y e^{-y}\) is \(O_K((1+x^2)/\lambda^2)\). This follows by Taylor expansion of \(\log(1-y/\lambda)\) and bounding the exponential remainder by a constant times \((1+x^2)(1+y^4)/\lambda^2\) there. The discarded tails are exponentially small, since \(j/\lambda\to1\) and the exact factors are bounded by \(e^{-y/2}\) each for large \(\lambda\). Integrating \(y,y^2,y^3\) against \(e^{-2y}\) gives respectively \(1/4,1/4,3/8\). Including the prefactor yields
\[
\mathbf E[\cdots]=\tfrac14\left(1+\frac{x+1/4}{\lambda}
+O_K((1+x^2)/\lambda^2)\right).
\]
The two expansions give the stated square and the \(7/24\) offset. The Gaussian tail localization of the earlier proofs first reduces all possible extra negatives to \(|x|\le K\sqrt\lambda\). Within that band, if \(|x|\to\infty\) then the negative quadratic term dominates the uniform remainder and any bounded \(\lambda\Xi\). This reduces the rounding decision to bounded \(x\) and proves the stated accuracy. The same uniform maximum bound proves absence on the nominal critical curve. None of this identifies a canonical arithmetic frame.

**Archive transfer.** [Marked Smith stages](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/triangular-trace-smith-precision-reversals.md) keep the actual precision comparison. [Adaptive pivot charging](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/adaptive-pivot-charging/README.md) warns that the nearest allowed address, not a continuous extremum alone, controls the crossover. [Height-volume envelope](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/height-volume-envelope/README.md) suggests retaining the conditional slice mass: approximating the expectation by its limiting \(1/4\) would put the mode and the leading rounding constant in the wrong places.

The following numerical replay checks the local second term in the Poisson model. The proof, not the floating-point check, controls the actual binomial coefficients and the sign away from ties.

```js
console.log((() => {
function atom(lambda,j){
 let log=-lambda+j*Math.log(lambda);
 for(let i=2;i<=j;i++)log-=Math.log(i);
 return log;
}
function expectation(lambda,j){
 let s=0,m=Math.floor(lambda),p=Math.exp(atom(lambda,m)),v=p;
 for(let i=m;i>=0;i--){s+=v/((j+i)*(j+i-1));v*=i/lambda;}
 v=p;
 for(let i=m+1;i<=m+Math.ceil(16*Math.sqrt(lambda)+65);i++){v*=lambda/i;s+=v/((j+i)*(j+i-1));}
 return s*j*(j-1);
}
let rows=[];
for(const lambda of [20.4,50.4,100.4,200.4,500.4,1000.4]){
 let err=0;
 for(let j=Math.round(lambda)-3;j<=Math.round(lambda)+3;j++){
  const x=j-lambda;
  const lhs=lambda*(atom(lambda,j)+Math.log(expectation(lambda,j))+Math.log(4*Math.sqrt(2*Math.PI*lambda)));
  const rhs=7/24-0.5*(x-0.5)**2;
  err=Math.max(err,Math.abs(lhs-rhs));
 }
 rows.push([lambda,err]);
}
return rows;
})());
```
