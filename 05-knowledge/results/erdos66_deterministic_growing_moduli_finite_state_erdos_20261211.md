---
status: PROVED
scope: Deterministic necessary conditions for Erdős 66, not an existence or nonexistence proof
date: 2026-12-11
---

# Growing moduli and finite-state obstructions for the deterministic Erdős 66 problem

Use the ordered convention \(r(n)=(1_A*1_A)(n)\), including the diagonal.
Assume a putative solution of [Erdős #66](https://conjectures.io/problems/erdos66-erdos-66),
so \(r(n)\sim C\log n\), \(C>0\). Write \(S(x)=\sqrt{x\log x}\).

**1. Local modular test.** Take any \(q=q(x)\) with \(q=o(x)\).
Use any two fixed nondegenerate bounded scale intervals \(I,J\subset[0,\infty)\),
and draw \(a,b\) independently and uniformly from
\(A\cap xI,\ A\cap xJ\), respectively. If \(P^\pm(h)\) denotes the
law of \(a\pm b\bmod q\), then
\[
       q\sum_{h\bmod q}|P^\pm(h)-1/q|^2=o(1). \tag{1}
\]
This holds for sharp interval cutoffs, even for two different intervals.
In particular if \(q\to\infty\) as well, **every** set of \(O(\sqrt q)\)
residues contains only \(o(|A\cap xI|)\) of the points in \(A\cap xI\),
uniformly in the selected residues. Half-dimensional periodic digit
projections, even along a subsequence and with many other digits
unrestricted, cannot carry a positive fraction of this basis.

**2. Finite-state obstruction.** No integer base \(b\ge2\) and no set
whose count \(a_k=|A\cap[1,b^k)|\) has a rational generating function
can even satisfy \(r(n)\asymp\log n\) eventually. This includes every
fixed-base automatic set and every fixed finite transition matrix for
padded word counts. The obstruction is the required half-integer pole
order \(3/2\), not a lack of an additive basis in the automatic class.

**3. Fluctuation benchmark.** In the ordered convention,
\[
 \liminf_{s\downarrow0}
 \frac{\sum_{n\ge2}e^{-2sn}|r(n)-C\log n|^2}
      {\sum_{n\ge2}e^{-2sn}\log n}\ \ge C. \tag{2}
\]
Thus the pointwise error cannot be \(o(\sqrt{\log n})\). This last
consequence is in the classical Erdős–Sárközy/Horváth family; see
[Horváth's primary abstract](https://real.mtak.hu/65700/) for more
general profiles. The independent proof here records the Abel
mean-square form in the ordered convention; no claim of priority for
the square-root pointwise bound is made.

## The exact scale and residue transfer

Put \(F(s)=\sum_{a\in A}e^{-sa}\). By the positive square-root identity,
\[
 F(s)^2=\sum_{n\ge2}r(n)e^{-sn}\sim C\log(1/s)/s,\qquad
 A(x)\sim\frac{2\sqrt C}{\sqrt\pi} S(x). \tag{3}
\]
The first equivalence follows by Abel summation or rescaling the
exponential integral. The second is the
[Karamata Laplace–Stieltjes theorem](https://www.ams.org/tran/2013-365-04/S0002-9947-2012-05751-5/)
for a nondecreasing function, with index \(1/2\) and
\(\Gamma(3/2)=\sqrt\pi/2\). In particular each nondegenerate fixed
scale interval has positive asymptotic mass on the \(S(x)\) scale.

For fixed \(\lambda>0\) let \(s=\lambda/x\), and let \(\mu_s\) be the
probability measure on residues modulo \(q\) obtained from the
weights \(1_A(n)e^{-sn}/F(s)\). The exact square identity on residues
gives
\[
 (\mu_s*\mu_s)(h)=F(s)^{-2}
    \sum_{n\equiv h\bmod q} r(n)e^{-sn}.
\]
The sequence \(w_n=e^{-sn}\log n\), \(n\ge2\), is nonnegative and
unimodal, with variation \(O(\log(1/s))\). Grouping into blocks of
length \(q\) shows that sampling one position per block differs
from \(q^{-1}\sum w_n\) by at most its total variation (include the
zero weights at \(0,1\)). This error is relatively \(O(qs)\).
For each fixed \(\delta>0\), all but finitely many \(r(n)-C\log n\)
are at most \(\delta\log n\) in absolute value, while the finite
prefix contributes \(O_\delta(1)=o(\log(1/s)/(qs))\).
It follows that \(\sup_h|q(\mu_s*\mu_s)(h)-1|=o(1)\)
for the entire modulus range \(q=o(x)\).
With Fourier convention \(\widehat \nu(j)=\sum_h\nu(h)e^{2\pi ijh/q}\),
Parseval gives
\[
            \sum_{j\ne0}|\widehat\mu_s(j)|^4=o(1). \tag{4}
\]
For fixed \(q\) this already identifies the individual residue
densities asymptotically after Tauberian inversion. For growing \(q\),
(4) is a stronger effective-support test than testing one mode at a time,
but does not say the single-point measure is uniform in total variation.

## Passing from exponential probes to sharp intervals

Here is the transfer needed for (1). Normalize all discrete weights
in this paragraph by \(S(x)\). Let \(\nu_x\) be the residue image of
\(1_A(n)e^{-n/x}/S(x)\).
It has bounded mass and \(\|\nu_x*\nu_x\|_\infty=O(1/q)\) by
the previous argument. For any signed coefficient sequence \(g_n\)
with absolute values dominated by \(K1_A(n)e^{-n/x}/S(x)\)
with fixed \(K\), let \(g\) be its residue image and \(g^\#\) the
image of the absolute values. Then
\[
 \sum_j|\widehat g(j)|^4=q\|g*g\|_2^2
       \le q\|g^\#*g^\#\|_\infty\|g^\#*g^\#\|_1
       \ll K^2\|g^\#\|_1^2. \tag{5}
\]
This controls localization error independently of the growing modulus.

For a fixed bounded interval \(I\), write \(y=n/x\), \(t=e^{-y}\).
The function \(1_I(y)e^y\) is bounded, and in the \(t\)-coordinate
it is continuous except at the two endpoints of \(I\); it vanishes
near \(t=0\). For each fixed small \(\delta>0\), smooth the two
endpoint jumps within \(\delta\)-neighborhoods in \(y\), staying uniformly
bounded, then approximate the resulting continuous function of \(t\)
uniformly to accuracy \(\delta\) by a polynomial \(P(t)\).
The weighted difference between \(1_I(y)\) and \(e^{-y}P(e^{-y})\)
is bounded by \(O_I(e^{-y})\) for all \(y\ge0\), and by
\(\delta e^{-y}\) outside the endpoint neighborhoods.
Thus the absolute residual mass after normalization by \(S(x)\) has
limsup \(o_{\delta\downarrow0}(1)\) by (3), including when an endpoint
is zero. Equation (5) bounds its Fourier \(\ell^4\) norm by the square
root of this mass, with constant independent of \(\delta\).
Meanwhile the approximant is a fixed finite sum of exponents
\(e^{-j n/x}\) with \(j\ge1\), and each normalized Fourier minor
vector tends to zero in \(\ell^4\) by (4). First let \(x\to\infty\)
with \(\delta\) fixed, then let \(\delta\downarrow0\).
After normalizing by \(|A\cap xI|\) instead of \(S(x)\), the
sharp-cutoff residue probability \(\mu_I\) still satisfies
\(\sum_{j\ne0}|\widehat\mu_I(j)|^4=o(1)\).

For intervals \(I,J\), Cauchy–Schwarz on the products of squared
Fourier magnitudes gives (1) for sums and differences; difference
only conjugates one transform. Also
\[
 \sum_h\mu_I(h)^2
 \le q^{-1}\bigl(1+\sqrt{q-1}
                  (\sum_{j\ne0}|\widehat\mu_I(j)|^4)^{1/2}\bigr)
 =q^{-1}+o(q^{-1/2}).
\]
A further Cauchy–Schwarz on any \(O(\sqrt q)\) residues proves
the no-concentration claim. Inverse collision probability is
\(\omega(\sqrt q)\) when \(q\to\infty\).
The probability of zero difference need not be asymptotic to \(1/q\);
(1) does not permit reading one distinguished bin as a relative estimate.

## Why even the two-sided logarithmic bound rules out finite states

If all sufficiently large \(r(n)\) lie between positive constant
multiples of \(\log n\), then
\[
 A(x/2)^2 \le \sum_{n\le x}r(n)\le A(x)^2
 \quad\Longrightarrow\quad A(x)\asymp S(x).
\]
Consequently \(a_k\asymp b^{k/2}\sqrt{k}\).
If \(R(z)=\sum_{k\ge0}a_kz^k\) were rational, its radius of
convergence would be \(\rho=b^{-1/2}\).
On the positive radius \(z=\rho e^{-\tau}\) one would have
\(R(z)\asymp\sum_k\sqrt{k}e^{-\tau k}\asymp\tau^{-3/2}\).
A rational function at this point is bounded or has an
integer-order pole, impossible. For an automatic set the padded
length-\(k\) accepted-word count has form \(u^\top M^k v\)
after separating zero if necessary, so the generating function
is rational. Neither an assumption on primitive eigenvalues nor
a no-periodicity assumption is needed.

## Minor-arc variance in the ordered convention

Write \(F_s(\theta)=\sum_{a\in A}e^{-sa+ia\theta}\) and
\(G_s(\theta)=C\sum_{n\ge2}e^{-sn+in\theta}\log n\).
Use normalized Haar measure \(d\theta/(2\pi)\) on the circle. Then
\(\int|F_s|^2=F(2s)\), using \(1_A^2=1_A\). Let
\(L=\log(1/s)\) and keep only the arc complement
\(B_s=\{sL^3\le|\theta|\le\pi\}\).
The omitted mass of \(|F_s|^2\) is at most
\(O(sL^3 F(s)^2)=O(L^4)=o(F(2s))\).
Hence \(\|F_s^2\|_{L^2(B_s)}\ge \int_{B_s}|F_s|^2
=(1-o(1))F(2s)\) by Cauchy–Schwarz.
The variation bound for \(w_n\), followed by one discrete
summation by parts, gives \(|G_s(\theta)|\ll_C L/|\theta|\).
Then \(\int_{B_s}|G_s|^2\ll L^2/(sL^3)=o(F(2s)^2)\).
By the reverse triangle inequality and coefficient Parseval,
\[
 \sum_{n\ge2}e^{-2sn}|r(n)-C\log n|^2
 =\|F_s^2-G_s\|_2^2
 \ge(1-o(1))F(2s)^2\sim C L/(2s).
\]
This proves (2), and if the eventual pointwise bound had coefficient
strictly smaller than \(\sqrt C\) it would contradict (2).
No square-root estimate here forbids \(o(\log n)\).

## What this changes for a construction

A successful multiscale digit construction must evade a finite
transition count, and prevent concentration in \(O(\sqrt q)\) residues
at all growing sublinear moduli, even inside independently chosen
macroscopic slices. These are checks on the deterministic conjecture
itself, not on a Bernoulli seed or a particular repair policy. They
are only necessary conditions; a construction can pass them without
having the desired pointwise additive convolution.

## Exact finite identity replay

The plus/minus energy identity behind (1) holds without asymptotics.
This checks all ordered pairs of nonempty subsets on cyclic groups of
orders 3 through 8, 86,358 cases. It tests the convolution conventions only.

~~~javascript
let checks=0;
for(const q of [3,4,5,6,7,8]){
  for(let a=1;a<(1<<q);a++)for(let b=1;b<(1<<q);b++){
    const S=Array(q).fill(0),D=Array(q).fill(0);
    for(let i=0;i<q;i++)if(a>>i&1)for(let j=0;j<q;j++)if(b>>j&1){
      S[(i+j)%q]++;D[(i-j+q)%q]++;
    }
    const E=h=>h.reduce((s,x)=>s+x*x,0);
    if(E(S)!==E(D))throw Error(q+":"+a+":"+b);
    checks++;
  }
}
console.log(checks);
~~~
