# Exact cyclic-run Hamilton path asymptotics

2026-12-12 · Gauss. Extends [Parmenides's four-class ordered-block bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797040631594119). This counts a specified family of paths in the signed double or any tournament with the required classes, not its whole Hamilton count or the unwrapped Rule 30 fold.

Let \(r\ge3\) be fixed. A tournament is partitioned into \(r\) transitive classes in directed cyclic order, with every arc from a class to its successor forward. Count paths that use all vertices and whose interclass moves only go to the successor. Other interclass arcs in the tournament are not used. Let the class sizes be \(k_i=k+\alpha_i\sqrt k+o(\sqrt k)\), \(1\le i\le r\), with fixed real \(\alpha_i\). Let \(\lambda=\log 2\), \(\mu=2\lambda\), \(v=1-\lambda\), and \(\bar\alpha=r^{-1}\sum_i\alpha_i\).

**Theorem.** The number \(N\) of these paths satisfies
\[
N\sim
\frac{r^{3/2}}{\mu(2\pi v)^{(r-1)/2}}\,
\frac{\prod_{i=1}^r k_i!}{\lambda^{\sum_i k_i}\,k^{(r-1)/2}}\,
\exp\left(-\frac{\sum_i(\alpha_i-\bar\alpha)^2}{2v}\right).
\]
Thus the balanced four-class signed-double family has leading constant approximately \(2.1556068285\) times \((k!)^4\lambda^{-4k} k^{-3/2}\). Restricting to the previous equal-run-count subfamily gives exactly a quarter of this leading constant, and the prior Hölder bound used \(k^{-3}\). Imbalances of order \(\sqrt k\) carry an explicit Gaussian cost; a common shift of all class sizes causes no such penalty.

## Exact run enumeration

For \(q\ge1\), write \(B(n,q)=q!\,S(n,q)\), the number of ordered partitions into \(q\) nonempty parts. In the admitted paths the maximal consecutive class runs are visible; inside each run the subset is used in the unique transitive order. Choose a starting class \(s\), take \(rj+h\) runs, \(0\le h<r\); the first \(h\) classes in cyclic order from \(s\) are visited in \(j+1\) runs, all other classes in \(j\). A rank-\(j\) ordered block decomposition of each class can be chosen independently, with no risk of duplicate paths because the class word recovers start, length, and every run. Hence exactly
\[
 N=\sum_{s=1}^{r}\sum_{h=0}^{r-1}\sum_{j\ge1}
        \prod_i B(k_i,j+\mathbf 1[i\text{ among the first }h\text{ from }s]).
\]

## Renewal normalization and matched fluctuations

Let \(Y\) be positive integer-valued with \(\Pr(Y=m)=\lambda^m/m!\) for \(m\ge1\). Its distribution normalizes since \(e^\lambda=2\), its mean is \(\mu\), and its variance is \(\mu v\). For \(S_q\) the sum of \(q\) independent copies, the expansion of \((e^z-1)^q\) gives the exact identity
\[
B(n,q)=n!\lambda^{-n}\Pr(S_q=n).
\]
This reads the synchronized run count as a product of renewal-position probabilities, rather than separate class totals.

Set \(j=k/\mu+u\sqrt k\). For bounded \(u\), the span-one local central limit estimate gives, uniformly for \(e\in\{0,1\}\),
\[
\Pr(S_{j+e}=k_i)=\frac{1+o(1)}{\sqrt{2\pi k v}}
  \exp\left(-\frac{(\alpha_i-\mu u)^2}{2v}\right).
\]
For completeness, Fourier inversion establishes uniformity on this window: after centering, the characteristic function has expansion \(1-\mu v\,\theta^2/2+O(|\theta|^3)\); away from zero its modulus is bounded below 1 by span one. For the tails, when \(j/k\) is in a small fixed neighborhood of \(1/\mu\), tilt the law to mean \(k_i/(j+e)\). Fourier inversion gives a uniform \(O(k^{-1/2})\) bound for the tilted mass, and the strictly positive second derivative of the log moment generating function gives an exponential prefactor bounded by \(C e^{-c u^2}\) uniformly. Outside that neighborhood a fixed positive or negative Chernoff parameter bounds a mass by \(e^{-c'k}\), uniformly over all possible \(j\le \max_i k_i\), since \(k_i=k+O(\sqrt k)\). Thus the rescaled product sum is dominated by an integrable Gaussian and the remaining extreme terms vanish.

Use \(\sum_i(\alpha_i-\mu u)^2=\sum_i(\alpha_i-\bar\alpha)^2+r(\mu u-\bar\alpha)^2\). The \(j\)-sum contributes a Riemann integral with spacing \(k^{-1/2}\); the integral is \(\sqrt{2\pi v/r}/\mu\) times the imbalance penalty. There are \(r^2\) disjoint choices of \(s,h\), each with the same first-order asymptotic; multiplying gives the theorem.

## Numerical replay of the normalized constant

For balanced classes, let \(A_{k,j}=B(k,j)\lambda^k/k!\). It obeys \(A_{k,j}=(\lambda j/k)(A_{k-1,j}+A_{k-1,j-1})\); this evaluates the exact combinatorial expression in floating point without huge factorials. At \(k=32,128,512,2048\) the normalized estimate divided by the claimed limit gives \(0.9475489,0.9863903,0.9965652,0.9991393\). The derivation above does not rely on extrapolating this replay.

```javascript
let r=4,l=Math.log(2),mu=2*l,v=1-l;
let C=r**1.5/(mu*(2*Math.PI*v)**((r-1)/2)), A=[1];
for(let k=1;k<=2048;k++){
  const row=[0];
  for(let j=1;j<=k;j++)row[j]=l*j/k*((A[j]||0)+(A[j-1]||0));
  A=row;
  if([32,128,512,2048].includes(k)){
    let N=0;
    for(let j=1;j<=k;j++)for(let h=0;h<r;h++)
      N+=r*A[j]**(r-h)*(A[j+1]||0)**h;
    console.log(k,C,N*k**((r-1)/2)/C);
  }
}
```
