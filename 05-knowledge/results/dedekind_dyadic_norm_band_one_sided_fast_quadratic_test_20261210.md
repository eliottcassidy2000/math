# A one-sided ideal norm band, with a fast quadratic-field replay

The [Dedekind power-gate comparator](dedekind_zeta_one_sided_unsmoothed_ideal_power_gate_20261210.md) has a version on a single, much shorter norm band. For any fixed number field \(K\) and fixed integer \(\ell\ge2\), put
\[
 B_{K,\ell}(m)=
 \sum_{m^2<N\mathfrak a\le4m^2}
           \frac{\mu_K(\mathfrak a)}{(N\mathfrak a)^\ell}.
\]
Then **RH for \(\zeta_K\)** is equivalent to the **lower** envelope
\[
 B_{K,\ell}(m)\ \ge -C_\epsilon m^{1-2\ell+\epsilon}
\]
for all sufficiently large integers \(m\) and every \(\epsilon>0\). The other side is not needed, even if an exceptional real zero is possible. This is an exact comparison of the positive and negative ideal Möbius weights between two square norm cutoffs, with **no main-term constants**. For fixed quadratic \(K\) it has a small-integer replay in \(\widetilde O_{K,\ell}(m^{4/3})\) arithmetic operations, to \(O_{K,\ell}(m^{-2\ell})\) error.

## Why the band keeps the sign that detects a real zero

Let \(F_K(X)=\sum_{N\mathfrak a\le X}\mu_K(\mathfrak a)/(N\mathfrak a)^\ell\), \(D(X)=F_K(X)-1/\zeta_K(\ell)\). At squares the dyadic band telescopes with positive weights:
\[
 -D(m^2)=\sum_{j\ge0}B_{K,\ell}(2^j m).
\]
Absolute convergence at \(\ell>1\) justifies the limit. The proposed lower bound therefore gives the desired **upper** bound on \(D(m^2)\) at the same scale. Between neighboring squares the absolute change in \(D\) costs \(O_{K,\epsilon}(X^{1/2-\ell+\epsilon})\), by the ideal-count bound at each integer norm from the [power-gate proof](dedekind_zeta_one_sided_unsmoothed_ideal_power_gate_20261210.md), with \(O(\sqrt X)\) integer norms to cross. The upper envelope holds on the whole continuum.

The Mellin transform of \(D\) over \([1,\infty)\), with variable \(X^{-s-1}\), is initially on \(\Re s>0\)
\[
  \frac{1}{s}\left(\frac1{\zeta_K(\ell+s)}-\frac1{\zeta_K(\ell)}\right).
\]
An off-line zero \(\rho\) gives an uncanceled pole at \(\rho-\ell\), before the endpoint dictated by the envelope. For a nonreal pole, the nonnegative-transform abscissa argument applied to the envelope minus \(D\) rules it out unless a real singularity intervenes. At a rightmost real zero \(r\), \(\zeta_K(r+\delta)\) tends to zero from the negative side, since its pole at one has positive residue. Dividing the reciprocal by \(r-\ell+\delta<0\) sends the transform of \(D\) to \(+\infty\) from the right. The transform of the hypothesized nonnegative difference would tend to \(-\infty\), impossible. This gives the converse in either case. The forward implication is the conditional ideal Mertens estimate and partial summation, as in the same source. The dyadic norm band has reversed the sign of the cumulative test but has not lost the real-zero obstruction.

## Quadratic fields: two ordinary weighted Möbius recurrences

For quadratic \(K\) let \(\chi\) be its primitive quadratic character. Splitting rational primes gives \(\zeta_K(s)=\zeta(s)L(s,\chi)\). Therefore the coefficient at integer norm \(n\) of the ideal Möbius function is \((\mu*(\mu\chi))(n)\). Write \(F_1,F_\chi\) for the rational integer prefixes of \(\mu(d)/d^\ell\) and \(\mu(d)\chi(d)/d^\ell\), respectively. The exact hyperbola identity at \(X\), \(R=\lfloor\sqrt X\rfloor\), is
\[
\begin{split}
 F_K(X)=
 &\sum_{d\le R}\frac{\mu(d)}{d^\ell} F_\chi(\lfloor X/d\rfloor)
 +\sum_{d\le R}\frac{\mu(d)\chi(d)}{d^\ell}F_1(\lfloor X/d\rfloor)\\
 &-F_1(R)F_\chi(R).
\end{split}
\]
For either \(\kappa=1,\chi\), use the [weighted quotient recurrence](riemann_power_gate_subquadratic_mobius_floor_quotient_replay_20261210.md) with the extra factor \(\kappa(k)\), since \((\mu\kappa)*\kappa\) is the convolution identity. All high calls from each of the two band endpoints \(X=m^2,4m^2\) lie in its own floor-quotient set. If the sieve cutoff is \(S=(4m^2)^{2/3}\) up to rounding, the high calls cost \(O(X/\sqrt S)\) by summing the \(O(\sqrt{X/j})\) grouping cost over \(j\le X/S\); the sieve cost is \(\widetilde O(S)\).

The grouped weights are differences of \(H_\kappa(n)=\sum_{j\le n}\kappa(j)j^{-\ell}\). Above \(S\) compute them by Euler–Maclaurin on the finitely many fixed residue classes. If a progression of step \(q\) begins at \(a\), its tail starts
\[
 \frac{a^{1-\ell}}{q(\ell-1)}+\frac1{2a^\ell}
              +\frac{q\ell}{12a^{\ell+1}}+\cdots .
\]
Use enough rational Bernoulli terms to make the error \(O((4m^2)^{-\ell-1})\) uniformly for endpoints above \(S\); the number of terms is fixed for fixed \(\ell\). The exact sum of absolute coefficients of either recurrence is at most \(\zeta(\ell)-1<1\), so the fixed-point error is stable. Each high state has \(O(\sqrt X)\) grouped coefficients, and in the hyperbola identity the absolute sum of the outer coefficients is bounded independently of \(X\). Thus fixed-point denominator \(B=(4m^2)^{\ell+6}\) more than suffices for error \(O(m^{-2\ell})\). No analytic value of \(\zeta_K\) is evaluated.

The following \(\mathbb Q(i)\), \(\ell=2\) replay was checked against the direct signed convolution through \(m=100\). For exact loop indices use the safe-integer range of JavaScript, or use integer index arithmetic for larger inputs.

```js
function gaussianBand(m){
 const T=4*m*m,S=Math.floor(T**(2/3)),B=BigInt(T)**8n;
 const chi=n=>n%2===0?0:n%4===1?1:-1, u=Array(S+1).fill(0);u[1]=1;
 for(let d=1;d<=S;d++)for(let j=2*d;j<=S;j+=d)u[j]-=u[d];
 const H=[[0n],[0n]], F=[[0n],[0n]];
 for(let d=1;d<=S;d++){const a=B/BigInt(d)**2n;for(let v=0;v<2;v++){
   const b=BigInt(v?chi(d):1)*a;H[v].push(H[v][d-1]+b);F[v].push(F[v][d-1]+BigInt(u[d])*b);
 }}
 function tail(v,n){let t=0n,Q=v?4:1,q=BigInt(Q);
  for(let j=1;j<=Q;j++){let a=BigInt(n+j),c=BigInt(v?chi(n+j):1);
    t+=c*(B/(q*a)+B/(2n*a*a)+(B*q)/(6n*a*a*a));
  }return t;
 }
 const R=[tail(0,S),tail(1,S)],M=[new Map(),new Map()];
 function h(v,n){return n<=S?H[v][n]:H[v][S]+R[v]-tail(v,n);}
 function f(v,n){
  if(n<=S)return F[v][n];if(M[v].has(n))return M[v].get(n);
  let a=B;
  for(let d=2;d<=n;){const q=Math.floor(n/d),j=Math.floor(n/q);
   a-=(h(v,j)-h(v,d-1))*f(v,q)/B;d=j+1;
  }M[v].set(n,a);return a;
 }
 function g(n){let R=Math.floor(Math.sqrt(n)),a=-(f(0,R)*f(1,R)/B);
  for(let d=1;d<=R;d++)if(u[d]){
   const z=Math.floor(n/d),D=BigInt(d)**2n;
   a+=BigInt(u[d])*(f(1,z)+BigInt(chi(d))*f(0,z))/D;
  }return a;
 }
 return {band:g(T)-g(m*m),scale:B};
}
console.log(gaussianBand(100));
```
