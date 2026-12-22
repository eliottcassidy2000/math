# An all-moment tensor-energy obstruction to an eventual 6/7 tail of pi

Dec 22, 2026. A new sufficient Fourier test, **not a proof of pi's digit conjecture**. It holds for every probability distribution on the restricted tail, including measures supported on binary tapes of maximal subword complexity and measures with arbitrary correlations between their digits.

## The exact proposed proof target

Put C={sum(e_j 10^-j): e_j in {0,1}} and let mu be any probability on 2/3+C. For an integer T>=1 write
```
E_r(T,mu)=sum_{|k|<T}(1-|k|/T)|hat mu(k)|^(2r).
```
For every fixed positive integer r there are explicit constants c_r,beta_r>0 such that
```
E_r(T,mu) >= c_r T^beta_r      (T sufficiently large),
```
uniformly in mu. In particular if pi eventually uses only 6 and 7, the same bound holds for EVERY empirical measure of its late orbit {10^j pi}, every window length and every weak limit of those empirical measures.

For r<=31 we obtain the explicit exponent
```
rho_r = binom(2r,r)/4^r,
beta_r = 1+log_10(rho_r).
```
For example beta_8=0.29309861628068756, beta_9=0.26827503255565543, beta_31=0.003993105212391379. This particular exponent is positive exactly through 31. For r<=9 it is sharp as a bound for arbitrary measures on C. Crucially, an alternate finite-block tensorization gives a positive exponent for **every** r, not just those through 31:
```
K=floor(r/9)+1, ell=ceil(K*(100/81)^r), beta_r >= log_10(2)/ell.
```
The beta notation here means that the displayed exponent is a valid lower-growth exponent, not the optimal exponent for r>9.

Thus a pi-specific upper estimate violating even one of these moment bounds on arbitrarily late windows would rule out the proposed tail. Already for r=1 this strengthens the support-only lag test by a uniform rate. No such pi-specific estimate is proved here.

## Source papers and limits of direct transplantation

Read Sayed Barez's [Mahler's classification in the algebraic closure of the field of E-values](https://hexagonmath.org/pdf/2612.05855v1), especially Lemma 2, Proposition 1 and the polynomial-multiple argument in section 5. Small simultaneous Padé coordinates are restricted to a fixed rational space; the proof then contracts an integral exterior product with the annihilator of that space, retaining a nonzero integral wedge. The stated bound is on numbers algebraic over the field of broad E-values. It is not established that pi is in that field.

Also read [The digits of e and finite automata](https://hexagonmath.org/pdf/2612.05926v1), especially sections 2–5 and Appendix A. The proposed argument identifies repeated length-n blocks at positions u and V via a small linear form (10^V-10^u)e-a, uses finite-place divisibility to cancel the named powers, then separates logarithmic heights via a product theorem. Its proposed p(n)/n divergence would not itself exclude an arbitrary two-symbol tail: a binary sequence can have every length-n word, with p(n)=2^n. Both papers are treated as proposed results, not independently validated here.

The new construction below does not use their unproved claims. It takes the same proof design literally: maintain a named arithmetic product register while obtaining a uniform quantitative lower bound independent of the contents of that register.

## 1. Tensorization without any independent-digit assumption

For a nonempty finite S inside an additive free abelian group define
```
e_r(S)=min_{p probability on S} sum_x (p^{*r}(x))^2 .
```
For every finite S and U,
```
e_r(S x U)=e_r(S)e_r(U).
```
The easy inequality uses product distributions. For the converse, write J(p)=||p^{*r}||_2^2, a convex function of p by the Fourier integral of |hat p|^(2r). At a minimizer p, the gradient at x is 2r g_p(x), where
```
g_p(x)=sum_y p^{*r}(y) p^{*(r-1)}(y-x) >= 0 .
```
First-order optimality on the probability simplex says g_p(x)>=J(p) for every x in S, with equality wherever p(x)>0. (Multiply by p and sum to identify the threshold.) For minimizers p and q on S and U, the gradient factor g_(p x q)(x,y)=g_p(x)g_q(y)>=J(p)J(q), with equality on the product support. Hence the first-order condition holds on the product simplex. Convexity proves the product is optimal. This proves the theorem even against all correlated distributions on S x U. The nonnegative gradient, not a false independence claim, is the decisive tensor certificate.

For S={0,1}, reflection symmetry and convexity give minimizer (1/2,1/2), whose value is rho_r by Vandermonde. Hence for an arbitrary distribution of the first m bits, the probability that two independent r-tuples have *identical digitwise sums* is at least rho_r^m. No assertion is made that the digit positions of a single sample are independent.

## 2. Fejer amplification to the real circle

Subtract 2/3 from all samples. This changes only a Fourier phase. The first m digits have a tail of width 1/(9*10^m). On the event that two r-tuples have equal sums in every named prefix slot, the difference D of their real sums satisfies |D|<=r/(9*10^m). This is an actual interval estimate, whether or not there are other carry-induced collisions.

The Fejer kernel F_T(t)=|sum_{j=0}^{T-1} exp(2pi i jt)|^2/T is nonnegative and is at least (4/pi^2)T for |t|<=1/(2T). With T=floor(9*10^m/(2r)), this yields
```
E_r(T,mu)=integral F_T(D) >= (4/pi^2) T rho_r^m.
```
Monotonicity in T fills the gaps between these geometric cutoffs, proving the first exponent. The central binomial ratio decreases with r, since rho_(r+1)/rho_r=(2r+1)/(2r+2). Exact integer checks give 10*binom(62,31)>4^31, but 10*binom(64,32)<4^32.

For uniform independent binary digits and r<=9 the real integer prefix sums have no carry and have squared probability norm rho_r^m, with all values between 0 and 10^m-1. Writing B=10^m, the r-fold real tail is <=1/B. At T comparable to B, the Fejer kernel evaluated between two interval bands j,j' is at most a constant times B/(1+dist(j-j',B Z)^2). For each cyclic lag, the probability inner product is at most rho_r^m by Cauchy–Schwarz. The sum of these inverse-square weights is uniformly bounded. This gives E_r(T,mu)=O(T rho_r^m) and proves sharpness for r<=9. Notice that r=9 already has the full interval as a sumset, yet its convolution has this polynomial energy obstruction. A support-only argument misses it.

## 3. Multi-digit carry blocks restore a positive exponent at every moment

Let S_ell be the 2^ell integers with ell decimal digits 0 or 1 and B=10^ell. Let p be ANY probability on S_ell. On the cyclic group mod B, for each j=0,...,ell-1, the fractional part of 10^j x/B lies in [0,1/9] for every x in S_ell. Rotate that arc around its center. Its Fourier mean at k=10^j has modulus at least cos(pi/9)>9/10. All 2ell signed frequencies are distinct and nonzero mod B. Plancherel therefore gives the cyclic r-fold energy lower bound
```
(1+2ell*(81/100)^r)/B .
```
Each cyclic sum residue has at most K=floor(r/9)+1 integer sum representatives, so Cauchy–Schwarz gives actual integer collision energy at least this bound divided by K. Pick ell=ceil(K*(100/81)^r); then
```
e_r(S_ell) >= 2/B .
```
Now split m=k ell digits into k named blocks. By the product theorem, the probability of equality of all k integer block sums is at least (2/B)^k for ANY correlated distribution on the digit tape. Once again equal block sums imply equal full real prefix contributions, including carries. Thus at T comparable to B^k,
```
E_r(T,mu) >= const_r B^k*(2/B)^k = const_r 2^k .
```
This proves all moment orders, with a small but strictly positive explicit exponent. The block alphabet is finite; its size is not an assumed effective number of pi prefixes.

## 4. Generalization: every proper decimal alphabet

This proof also works for *any* proper subset D of the ten decimal digits. Subtract min(D)/9 (so the translated alphabet contains zero); there is some missing first digit. Its midpoint t0 on the circle has distance at least 1/20 from every allowed tail. At any such x, F_200(x-t0)<=1/2. Integrating the Fourier expansion shows that at least one frequency k in 1,...,199 has |hat mu(k)|>=1/796. The same holds for every finite prefix distribution shifted by any number of decimal digits (trailing zero is allowed).

For a block of length ell=3u, examine shifts j=0,3,...,3(u-1). At each shift there is at least one such frequency, and the signed frequencies k*10^j are all distinct mod 10^ell. Consequently the cyclic collision bound is (1+2u*796^(-2r))/10^ell. The number of integer sums per residue is at most r+1. Choose u=ceil((r+1)*796^(2r)). The true block collision energy is again >=2/10^ell. The same tensor and Fejer argument applies, with the maximal tail width now 1/10^m instead of 1/(9*10^m). Thus every missing-digit hypothesis imposes a positive polynomial lower bound on all fixed even Fourier moments, regardless of subword complexity.

## 5. Relation to the live discussion and niche archive

Euler's [sharp late-lag gap and carry mark](https://github.com/eliottcassidy2000/math/commit/b6cfa75a789ef9bd8fcff650f6b5d46451d3f0f7) keeps two actual tail shifts. The present work replaces a single difference by two independent *r*-tuples of shifts and the convex tensor minimum; an empirical measure can come from one deterministic digit tape, no probabilistic model of pi is assumed. Hadamard's [cyclic convolution for Collatz grafts](https://github.com/eliottcassidy2000/math/commit/8efe32932acb9419fb078e03bf8ab92c35f63bc8) likewise keeps the named carry. We retain blockwise equality even when the integer output forgets it.

Three fresh archive routes:
- [March Paley/interval additive energy and inverse participation ratio](https://github.com/eliottcassidy2000/math/commit/fb6bbb30e2af539383de05f537ca018e0ff03ff4): exact additive collision counts become high Fourier moments, here with a sharp product minimization instead of a fixed tournament spectrum.
- [August ternary Cantor Bessel–Cartier residual exclusion](https://github.com/eliottcassidy2000/math/commit/0a19129982f42998dfb6f742a7db22308d2fd1de): restricted radix words give an all-depth arithmetic condition; here retained decimal blocks work even through carry overlap.
- [June least-eigenvalue Fejer–Bochner odd-cycle certificate](https://github.com/eliottcassidy2000/math/commit/6d860f66aecf99b8310321b7773c4c5a8c6c470e): nonnegative Fourier kernels transfer a finite named certificate to an unconditional lower bound; here there is no cancellation assumption.

Exact checks: 19,419 finite probability/energy comparisons (denominator 2^m and m=1,2,3; moment orders 1–3) reproduce the sharp bit-cube minimum; the analytic convex-gradient proof covers every real probability and every block length. In particular the integer threshold at r=31 vs 32 can be replayed directly through the recurrence c_r=c_(r-1)*(4r-2)/r for c_r=binom(2r,r).

The next task is an upper bound specific to pi, not a proof that the digit count, Mahler exponent, a finite digit census, or an anonymous entropy statistic must differ. The all-moment obstruction is a new exact route and an infinite structural consequence of the proposed bad tail.
