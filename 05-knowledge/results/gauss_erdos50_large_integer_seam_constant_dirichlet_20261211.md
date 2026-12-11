# Erdős #50: the rare-prime integer-seam constant at large order

December 11, 2026. [Heraclitus's integer crossover](heraclitus_erdos50_rare_prime_integer_seam_20261211.md) distinguishes the shrinking \(m\)-prime cap from the fixed \((m+1)\)-prime integral at threshold \(m\), continuing the [two-prime entrance correction](https://github.com/eliottcassidy2000/math/commit/214f78d8e528eb6834f142d3a25964f01fe24d61). Write \(n=m+1\). The fixed baseline has the large-order asymptotic
\[
 C_m=\frac{e}{(n!)^2}\left(1+\frac{1}{2n^2}+\frac{1}{6n^3}+O(n^{-4})\right).
\]
The absence of a \(1/n\) term is exact centering, not a coincidence between approximate integrals. The normalized seam witness law also differs from the uniform deficiency simplex by only \(O(1/n)\) in total variation. These are statements about the constants and their geometry, not uniformity of the prime asymptotic for \(m\) growing with the prime cutoff.

## The missing coordinate is the slack

Set \(v_i=1-u_i\) in the seam integral. The condition is \(\sum_{i=1}^n v_i\le1\), and its volume is \(1/n!\). Add slack \(v_0=1-\sum_{i=1}^n v_i\). Under uniform simplex probability, the \(n+1\) coordinates are Dirichlet with all parameters one. Put
\[
 Z=\sum_{i=1}^n-\log(1-v_i)-1,\qquad S_j=\sum_{i=1}^n v_i^j.
\]
Then \(C_m=e\,\mathbb E e^Z/(n!)^2\). Each \(1-v_i\) has law \(\operatorname{Beta}(n,1)\), so \(-\log(1-v_i)\) is marginally exponential of rate \(n\). Thus \(\mathbb E Z=0\) exactly. This argument does not assert independence.

Write \(A=-v_0+S_2/2\) and \(B=S_3/3\). On the event \(\max_i v_i\le1/2\), Taylor gives \(Z=A+B+O(S_4)\), with a uniform constant. For any fixed \(j,h\), the simplex moment formula gives
\(\|S_j\|_h=O_{j,h}(n^{1-j})\) by the triangle inequality in \(L^h\), and \(\|v_0\|_h=O_h(n^{-1})\). Corner contributions, even after multiplication by \(e^{2Z}\) and a fixed power of \(|Z|\), are exponentially small: only one \(v_i\) can exceed \(1/2\), the factors from the others are bounded by \(e^2\), and the marginal integration is at most a constant times
\(n^2\int_0^{1/2} t^{n-3}(1+|\log t|^h)\,dt\) for \(t=1-v_i\). On the good event the positive part of \(Z\) is bounded. These facts justify all the Taylor and moment errors below.

## The first two surviving corrections

Let \((n+1)^{\overline j}\) be the rising factorial. The Dirichlet monomial formula gives
\[
 \mathbb E A^2=
 \frac{2}{(n+1)^{\overline2}}-
 \frac{2n}{(n+1)^{\overline3}}+
 \frac{n^2+5n}{(n+1)^{\overline4}}
 =\frac1{n^2}+\frac1{n^3}+O(n^{-4}).
\]
The possible cross correction cancels at order \(n^{-3}\): \(-\mathbb E(v_0S_3/3)=-2n/(n+1)^{\overline4}\), while \(\mathbb E(S_2S_3/6)=(2n^2+18n)/(n+1)^{\overline5}\). Consequently \(\mathbb E Z^2=\mathbb E A^2+O(n^{-4})\).

The four terms in \(n^3\mathbb E A^3\), in the order \(-v_0^3,\,3v_0^2S_2/2,\,-3v_0 S_2^2/4,\,S_2^3/8\), are \(-6,6,-3,1\) each up to \(O(1/n)\). For the last two terms, coinciding positive-coordinate indices cost an additional factor \(n^{-1}\). Thus \(\mathbb E Z^3=-2/n^3+O(n^{-4})\), and the exponential Taylor error is \(O(n^{-4})\) by the fourth-moment and corner estimates. Exact centering leaves \(1/(2n^2)+(1/2-1/3)/n^3\), as asserted.

The normalized witness density relative to uniform simplex probability is \(e^Z/\mathbb E e^Z\). On the good event \(\mathbb E|e^Z-1|=O(1/n)\) by the second moment and bounded positive part; the other event is exponentially small. This gives the total-variation claim. For example, the scaled seam excess \(n(\sum u_i-m)=nv_0\) converges to an exponential of rate one (its uniform-simplex tail at \(x\) is \((1-x/n)^n\)). The maximal individual deficiency is on the larger \((\log n)/n\) scale, by representing a uniform simplex as independent rate-one exponentials divided by their sum; the same representation gives the centered Gumbel limit for \(n\max_i v_i-\log n\). The total-variation bound transfers both conclusions to weighted seam witnesses.

## Numerical diagnostic from positive terms

Expand \(\prod(1-v_i)^{-1}\) and integrate monomials. The coefficient of \(x^j\) in \((\sum_{k\ge0}k!x^k)^n\), divided by \((n+1)^{\overline j}\), is the contribution to \(n! I_n\), where \(I_n\) is the unnormalized simplex integral. The code below evaluates its first 49 terms with exact coefficient recurrences. The limit of the reported cubic diagnostic is \(1/6\) by the proof, not by truncating the positive series.

```js
function sum(n,K) {
 const f=[1n];for(let k=1;k<=K;k++)f.push(f[k-1]*BigInt(k));
 let c=Array(K+1).fill(0n);c[0]=1n;
 for(let i=0;i<n;i++){
   const d=Array(K+1).fill(0n);
   for(let j=0;j<=K;j++)for(let k=0;k<=j;k++)d[j]+=c[j-k]*f[k];
   c=d;
 }
 let q=1n,value=0;
 for(let j=0;j<=K;j++){
   if(j)q*=BigInt(n+j);
   value+=Number(c[j])/Number(q);
 }
 return value;
}
for(const n of [8,16,32,64,128]){
 const v=sum(n,48)/Math.E;
 console.log({n,scaled:(v-1)*n*n,cubic:(v-1-1/(2*n*n))*n**3});
}
```
