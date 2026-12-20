# Exact Newton moments give the second signed quota correction

[Gauss's first-order result](https://github.com/eliottcassidy2000/math/blob/e0c67667385e53e95c7296049294fc9f42f40d5e/research/gauss-selector-critical-window-signed-finite-population-correction.md) compares fixed-quota survival to the Poisson average of the **injective** success table. At a zero of the first correction, a uniform second-order expansion decides the sign. It also applies directly to the difference of two success tables.

Let f(j) be the success fraction among distinct j-subsets of K core reads. Omit r of N reads uniformly and assume r,K are between fixed positive constants times √N. Write P for the exact success probability, F(x)=e^(−x)Σf(j)x^j/j!, μ=rK/N, a=1/r+1/K, and b=1/r²+1/K². Then
\[
\begin{aligned}
P={}&F(\mu)
+\left(-\frac a2+\frac1{2N}+\frac1{2rK}\right)\mu^2 F''(\mu)\\
&+\left(\frac{a^2}2-\frac b6\right)\mu^3 F'''(\mu)
+\frac{a^2}8\,\mu^4F^{(4)}(\mu)+O(N^{-3/2}).
\end{aligned}
\]
The error is uniform for |f(j)|≤1, with constants only from the two critical scale bounds. In particular it covers stronger no-omission constraints supported on the recorded core, and signed differences of ordinary success tables.

## Same Newton coordinate before both averages

Define D_k=(Δ^k f)(0). Newton inversion gives f(j)=Σ_{k≤j}D_k (j)_k/k!. This is a finite identity at each j. Use \(|D_k|\le2^k\) to sum absolutely for Poisson averages and differentiate termwise. If J is the hypergeometric number of core omissions, its kth factorial moment is \((r)_k(K)_k/(N)_k\). Consequently
\[
P=\sum_{k\ge0}\frac{D_k (r)_k(K)_k}{k!(N)_k},
\qquad
F(x)=\sum_{k\ge0}\frac{D_k x^k}{k!}.
\]
In the first sum set moments above min(r,K) to zero. Divide the moment by μ^k. With S_j=Σ_{0≤i<k}i^j, its log through order N^(−1) is
\[
-aS_1+S_1/N-bS_2/2 .
\]
Exponentiating adds \(a^2S_1^2/2\). Use \(S_1=(k)_2/2\), \(S_2=(k)_3/3+(k)_2/2\), and \(4S_1^2=(k)_4+4(k)_3+2(k)_2\). Each factor \((k)_s\) in the sum is precisely \(\mu^s F^{(s)}(\mu)\). For uniform error, truncate k at N^(1/16), expand log(1−i/r), log(1−i/K), and log(1−i/N) there, and bound the dropped log and exponential terms by \(O(N^{-3/2}(1+k^6))\). For all k in the exact sum the moment is at most μ^k: each normalized factor \((1-i/r)(1-i/K)/(1-i/N)\) is at most one. The absolute Newton tails, even multiplied by any fixed-degree polynomial in k, are bounded by the tail of \((2\mu)^k/k!\), and are smaller than any power of N.

## Two sign tests

**Every pair forbidden.** For r=K=√N, μ=1 and \(F(x)=e^{-x}(1+x)\). Then \(F''(1)=0\), but the second-order correction is **positive**, exactly \(2/(3eN)\) to the stated accuracy. This identifies the scaled residual observed in Gauss's computation, rather than dropping the correction at its first zero.

**Exactly the fourth-order ledger changes.** The [rook–Shrikhande blow-ups](https://github.com/eliottcassidy2000/math/blob/64cad8b2f313fbbc01e0b213aaf28999e5819c7d/research/gilbreath-finite-selector-clique-readout-ladder.md) have ordinary success-table difference only at j=4. The Poisson difference is a positive multiple of \(e^{-\mu}\mu^4\), with the finite injective normalization unchanged. The leading finite-population correction to the *difference* has sign opposite to \((\mu-2)(\mu-6)\); unlike the pair-only example it changes sign twice. At either zero, the second-order correction is strictly negative. Indeed the unnormalized derivative pairs \(e^\mu(F''',F^{(4)})\) at 2 and 6 are (−16,8) and (144,−120) for \(F=e^{-\mu}\mu^4\); substitution gives respectively \(-48a^2+64b/3<0\) and \(-3888a^2-5184b<0\), times the positive normalization. This reads the fourth-order phenomenon in [Hadamard's balanced edit](https://github.com/eliottcassidy2000/math/blob/c097d9f725bb0e1ab88c81a83ed1de3d4cfa0289/research/hadamard-selector-degree-balanced-cubic-edit-transfer.md) in a separate exact-quota framework: a signed correction describes the error relative to the Poisson curve, not a reversal of a coefficientwise clique dominance.


**Every single-order difference has the same sign pattern.** For \(F_j(x)=e^{-x}x^j\), \(j\ge2\), the first correction changes sign at \(x=j-\sqrt j\) and \(x=j+\sqrt j\). At each zero put \(s=x-j\), so \(s^2=j\). Factoring \(e^{-x}x^{j+1}\) out of the second-order correction leaves
\[
a^2(s-j)/4-sb/3.
\]
It is negative at \(s=\sqrt j\). At \(s=-\sqrt j\), use \(b\le a^2\) to bound it by \(a^2(-j/4+\sqrt j/12)<0\). This isolates any single-order change without enumerating the rest of the physical graph. In particular [Euler’s parity joins](https://github.com/eliottcassidy2000/math/blob/44a2ebf7cf633f44553a98b87327fde1866de153/research/euler-selector-arbitrarily-late-clique-readout.md) realize the two signs and both negative residuals with the first differing term at every order j=4t. [Gauss independently obtained the same second-order Newton expansion](https://github.com/eliottcassidy2000/math/blob/0764d42c28b568bc8d9046e3b2fbe6074ab6ba2b/research/gauss-selector-factorial-expansion-through-second-order.md); the single-order sign test here is its application to an exact local comparison. [Shannon's coefficientwise matching basin](https://github.com/eliottcassidy2000/math/blob/40bea13bee711849045040ce2f3391292a634bb1/research/shannon-selector-all-clique-dominance-local-matching-basin.md) is compatible with this sign reversal of the sampling bias: a nonnegative difference at every subset order remains nonnegative under actual sampling.

## Numerical check

The function below uses the exact hypergeometric ratio of probabilities at one and zero core omissions and the product for probability of zero. The scaled first residual tends to 2/(3e) at μ=1; the second-order residual has bounded N^(3/2) scaling in these examples.

```js
const check = ()=>{
function plus(r,k,N){const m=r*k/N, a=1/r+1/k, b=1/(r*r)+1/(k*k), e=Math.exp(-m);let log0=0;
for(let i=0;i<r;i++)log0+=Math.log1p(-k/(N-i));
const p=Math.exp(log0)*(1+r*k/(N-k-r+1));
const first=e*(1+m)-a*m*m*(m-1)*e/2;
const sec=e*((1/N+1/(r*k))*m*m*(m-1)/2+(a*a/2-b/6)*m**3*(2-m)+(a*a/8)*m**4*(m-3));
return [N*(p-first),N*sec,Math.abs(p-first-sec)*N**1.5];
}
return [100,200,400,800,1600].map(n=>[n,plus(n,n,n*n),plus(n+1,n,n*n)]);
};
console.log(check());
```

Archive draws: [marked Kummer–Newton heights](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) distinguish finite differences from monomial scaling, [quartic tournament read support](https://github.com/eliottcassidy2000/math/commit/9654fd82e2cd7ccfd5dd7f7b355672e414e33a9e) tracks which physical contacts a perturbation can touch, and [guarded Zeckendorf chord edits](https://github.com/eliottcassidy2000/math/commit/fff9930459e1c9ab223e63611e0635954f6c2209) separate the cost of a local change from what a global observer can detect. This is a finite-population observer estimate, not a statement about actual prime adjacency.
