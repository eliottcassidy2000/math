# The Syracuse Fourier contraction survives fixing the total clock

**PROVED (geometric Syracuse law, not integer-orbit convergence).** Let \(A_i\ge1\) be independent geometric exponents, \(S_j=\sum_{i=1}^j A_i\), and
\[
 Y_k=\sum_{j=1}^k3^{j-1}2^{-S_j}\pmod{3^k}.
\]
Let \(H_{k,s}\) be the primitive additive Fourier row of \(Y_k\) conditioned on \(S_k=s\); use normalized counting norms over primitive coordinates. For \(s>k\) put \(r=1-k/s\), \(a=1/(1+r)\), \(b=r/(1+r)\), and use the contraction factors below. For every \(1\le p<\infty\),
\[
 \|H_{k,s}\|_p
 \le \min\left(1,\ C\,\frac{s}{k}\sqrt{kr+1}\ C_p(r)^{k-1}\right).
\]
In particular \(\|H_{k,s}\|_2\) is exponentially small throughout every compact positive-excess slope band \(1+\eta\le s/k\le M\), despite conditioning on a deterministic total valuation clock. This applies regardless of the original geometric parameter, because the conditioned word is uniform.

There is a separate **exact** binary extra-delay edge: among words with each exponent in \(\{1,2\}\) and exactly \(d\) twos, for any probability weights on those words the squared primitive \(L^2\) norm is precisely their collision probability. For uniform words it is \(1/\binom{k}{d}\).

## Complex clock marking

Take \(\Pr_r(A=j)=(1-r)r^{j-1}\), \(j\ge1\). Put a factor \(e^{i\theta A}\) on each gap and denote the resulting Fourier row by \(F_{k,r,\theta}\). Its phase-twisted lift is
\[
 K_{r,\theta}=(1-r)\sum_{j\ge1}r^{j-1}e^{ij\theta}T^j
 =a e^{i\theta}T W_r+b e^{2i\theta}T^2 W_r,\qquad
 W_r=(1-r^2)(1-r^2 e^{2i\theta}T^2)^{-1}.
\]
Here \(W_r\) is an operator, applied to the lower row after multiplication by the phase \(e_{3^k}(2^j)\). Its coefficient moduli sum to one and it preserves the same twisted subspace as in the [all-\(p\) lift note](collatz_syracuse_sharp_all_p_lift_and_fourier_sparsity_20261211.md). The odd/even terms still have opposite fiber harmonics. Their phases may change with \(\theta\), but the angle bound and concavity/convexity argument were uniform in phase and arbitrary in the two amplitudes. Thus the constants, sharp uniformly over levels and \(\theta\) by the \(\theta=0\) near-extremizers, are
\[
 C_p(r)^p=\begin{cases}
 a^p+b^p,&1\le p\le2,\\
 [\,|a-b|^p+2(a^2+ab+b^2)^{p/2}\,]/3,&2\le p\le4,\\
 [\,1+2(a^2-ab+b^2)^{p/2}\,]/3,&4\le p<\infty .
 \end{cases}
\]
The unconditioned first marked row has norm at most one. Hence the uniform bound on \(\|F_{k,r,\theta}\|_p\) is \(C_p(r)^{k-1}\). Integrating \(e^{-is\theta}F_{k,r,\theta}\) over the circle recovers the desired coefficient row, multiplied by \(\Pr_r(S_k=s)\). Taking norms inside this integral does not require an independence claim after conditioning. Since the conditional law is independent of \(r\), choose \(r=1-k/s\). Then
\[
 \Pr_r(S_k=s)
  =(k/s)\binom sk(k/s)^k(1-k/s)^{s-k}
  \ \gg\ \frac{k/s}{\sqrt{kr+1}}
\]
by elementary Stirling bounds for a binomial count at its mean. This proves the assertion. More explicitly \(C_2(r)^2=(1+r^2)/(1+r)^2\), so \(C_2(r)^{k-1}\le\exp(-(k-1)r/(1+r)^2)\); the exponent in magnitude is at least \(\frac29(1-1/k)\min(k,s-k)\). The prefactor remains explicit, and there is no uniform exponential assertion at \(s=k\), where the word is deterministic and the Fourier row unimodular.

## Exact binary edge and the full thin-excess law

Take two distinct binary-delay words and let \(i\) be the first differing position. Their first \(i-1\) endpoint summands agree. In their \(i\)-th terms, after removing \(3^{i-1}\), the residues modulo 3 differ because the two powers of \(2^{-1}\) have opposite parity in the exponent. Later summands vanish at that precision. Thus the endpoint difference has exact 3-adic valuation \(i-1\). With a fixed number of twos, \(i\le k-1\), so even the reductions modulo \(3^{k-1}\) of distinct endpoints differ. Averaging primitive additive characters of \(3^k\) on a difference gives 1 at zero modulo \(3^k\), \(-1/2\) at valuation \(k-1\), and zero otherwise. Only equal-word pairs contribute. This proves the weighted isometry and the binomial formula.

For the *full* conditioned geometric law with total excess \(d=s-k\le k\), the all-binary branch has mass
\[
 \beta=\frac{\binom{k}{d}}{\binom{k+d-1}{d}}
      =\prod_{j=0}^{d-1}\frac{k-j}{k+j}.
\]
The complement has row norm at most 1. Thus
\[
 \|H_{k,k+d}\|_2\le \beta\binom{k}{d}^{-1/2}+1-\beta
                  \le\binom{k}{d}^{-1/2}+d(d-1)/k .
\]
At \(d=1\) the binomial term is exact; for fixed \(d>1\) or more generally \(1\le d=o(\sqrt k)\), this controls a regime where the tilted estimate can be weak. This does not identify the exact norm for the unrestricted composition law at \(d>1\), since words with clustered extra delays can collide in ways the binary valuation proof excludes. Neither this result nor the tilted norm bound establishes pointwise mixing for every primitive frequency.

## Replay

Node: 174,251 exact comparisons of endpoints of binary-delay words through nine exponents, checking the claimed 3-adic valuation separately from the analytical contraction proof.

```js
let checks=0;
for(let k=1;k<=9;k++){
 const Q=3**k;
 const half=(Q+1)/2;
 function residue(mask){
  let a=1,b=1,s=0;
  for(let i=0;i<k;i++){
   a=a*half%Q;if(mask>>i&1)a=a*half%Q;
   s=(s+a*b)%Q;b=b*3%Q;
  }
  return s;
 }
 const val=Array.from({length:1<<k},(_,i)=>residue(i));
 for(let a=0;a<val.length;a++)for(let b=a+1;b<val.length;b++){
  let d=Math.abs(val[a]-val[b]), h=0;while(d&&d%3===0){d/=3;h++;}
  let i=0;while(!((a^b)>>i&1))i++;
  if(!d||h!==i)throw Error([k,a,b,h,i]);
  checks++;
 }
}
console.log({checks});
```
