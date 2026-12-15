# A prime-stable short jet for the actual Witt translation operation

**PROVED for a restricted input chart.** The [M58921 prime-field trace](https://github.com/eliottcassidy2000/absolute-shtuka/blob/88d96e73db80d4c4f50f2e7e93db3df9ecc42ca9/notes/project11-prime-field-pivot-and-joint-height-20261215.md) makes a useful question concrete: which entries of the derivative tables can be chosen from one rational packet as p varies? The following gives an exact packet for a short, one-variable Teichmüller translation at a *fixed base*. It does not supply the rest of the certificate matrix.

Work in F_p[t]/(t^(W+1)) with 1<=W<p. Translate a p-typical Witt vector x=(x_0,x_1,...) over F_p by [t]=(t,0,...). Write Δ_j=S_j(x,[t])−x_j for its j-th output change, and use L(u)=sum from k=1 to W of (−1)^(k−1)u^k/k. This is a polynomial over F_p because all those denominators are units.

Then Δ_0=t. For j>=1 the exact formula is
```
Δ_j = − Σ_(i<j, x_i≠0) x_i L(Δ_i/x_i).
```
In particular initialize Δ_1=−x_0 L(t/x_0) if x_0≠0 and 0 otherwise. For j>=1, use the one-step rule
```
Δ_(j+1) = Δ_j                                     if x_j=0,
Δ_(j+1) = Δ_j − x_j L(Δ_j/x_j)                    if x_j≠0.
```

## Derivation from the Witt polynomials

Lift the x_i to ordinary integers and evaluate the integral addition polynomials before reduction. Their ghost identity at j is
```
Σ_(i≤j) p^i [(x_i+Δ_i)^(p^(j−i)) − x_i^(p^(j−i))] = t^(p^j).
```
Here Δ_i in the identity is the integer polynomial, and each Δ_i has zero constant. For j>=1 the right side vanishes in the retained width. For i<j, a=j−i, only powers k<=W matter and each binomial coefficient is divisible by p^a:
```
binom(p^a,k)/p^a = binom(p^a−1,k−1)/k = (−1)^(k−1)/k mod p.
```
If x_i=0 mod p the terms vanish after dividing by p^j and reducing, since p^a−k>0. Otherwise x_i^(p^a−k)=x_i^(1−k) in F_p. The i=j term after division is Δ_j. Summation gives the first formula; subtraction of successive instances gives the one-step rule. Division has only been used on integer coefficients already divisible by the relevant power.

## Height and depth in this chart

When x_0≠0, the t-adic order of Δ_1 is 1. For W>=2 the prime p is odd: each nonzero entry x_j for j>=1 *doubles* the first nonzero degree, until it exceeds W and the entire retained translation jet becomes zero. The leading coefficient at a doubling step is the square of the previous leading coefficient divided by 2x_j. Zero entries leave the jet unchanged. For W=1 every nonzero doubling step likewise kills the jet. In particular a base vector [1] has Δ_j=−L(t) for all j>=1, not an ever-lengthening packet. At width 4 and base x_0=x_1=x_2=1 the first visible nonzero terms begin at t, t²/2, and t⁴/8 respectively, and one further unit entry kills the width-4 jet.

For a fixed integer base sequence, the same algorithm over Q provides a prime-independent width-W rational jet, simultaneously at every depth, for primes p>W avoiding the finitely many nonzero base entries used before vanishing. There are at most floor(log₂ W)+1 nonzero steps after initialization; if the sequence has fewer, the remaining steps are all zero. Thus only finitely many rational coefficients occur, and a common denominator clears them with a constant depending on that base prefix and W, **not on p or depth**. This also identifies a hostile boundary: widths reaching p are outside the proof, because the t^p term and kth binomial with k=p can no longer be discarded. The result does not transfer to a base x(p) picked afresh by balancing or elimination, or to unspecified widths growing with p.

The source uses [Witt derivative support tests in M01690](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M01690.lean#L15-L24), not just this scalar evaluation. Hence this is a genuinely bounded **subchart** of the released operations, not a uniform certificate for h. To transfer it one would need evidence that all decisive rows admit this fixed-base window, or an extension controlling the first width at p and the other independent slots. It provides no Gilbreath bound or absolute-shtuka reconstruction.
