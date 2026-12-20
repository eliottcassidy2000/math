# The exact linear term in the Gilbreath upper-wheel trim law

[Euler's duplicate-corrected ledger](https://github.com/eliottcassidy2000/math/commit/3a65117a93679766e3774de28b10b9e596d521) gives e log(X/e)+O(e) at wide trims; [Gauss's short-window transfer](https://github.com/eliottcassidy2000/math/commit/eea338114a770983252369245a24ca0835a3e706) reaches further down the scale. The pointwise second term is

    B_e = e log(p/e) + (1+gamma−log 6)e + o(e),

uniformly over primes p in [X,2X] and X^(1/3+epsilon) ≤ e ≤ X^(1−delta) for fixed positive epsilon,delta and a nonempty range. This counts bad folded displacements, not the number of consecutive-prime masks. Including or excluding the zero displacement changes only a bounded constant.

## Duplicate correction is a short reciprocal floor sum

In [Shannon's exact remainder rule](https://github.com/eliottcassidy2000/math/commit/84a914b58f3da5be5ff6363929463968e0660a08), write p=3k+delta0, r=k+e, with delta0∈{1,2}. Both parity cases combine to the single criterion r mod 2t≤2e for a nonzero folded displacement t. Since r>2e, this says t divides at least one integer in

    [L,U]=[ceil((r−2e)/2), floor(r/2)].

There are no omitted larger divisors since U<p/2. Write h=U−L+1=e+O(1). Duplicates occur only through t=e; every t≤e has at least one multiple since h≥e, and t>e has at most one. Thus if D is the sum of divisor counts across [L,U], the exact number of duplicates is

    C = Σ_(1≤t≤e) (floor(U/t)−floor((L−1)/t)−1)
      = h H_e−e + Σ_(1≤t≤e) ({(L−1)/t}−{U/t}).

There are no guessed average weights in the duplicate charge. The identity was also checked directly against the parity rule on 3,681 small prime/trim cases.

## Uniform error and the constant

For Y comparable to X, the standard second derivative estimate applied on a dyadic t-interval of scale T to exp(2π i jY/t) gives

    O((jX)^(1/2) T^(−1/2) + (jX)^(−1/2) T^(3/2)).

Use the bounded-variation discrepancy bound with Fourier cutoff H comparable to T/X^(1/3) on T≥2X^(1/3). The contribution from such a block to Σ({Y/t}−1/2) is O(X^(1/3)+T^(3/2)/sqrt(X)); at smaller T use the trivial bound. Sum the blocks to get O(X^(1/3)log X + e^(3/2)/sqrt(X))=o(e) in the stated range. This covers both reciprocal sums, so C=h(log e+gamma)−e+o(e).

For D, [Ivić–Zhai's pointwise short-interval bound (3.1)](https://arxiv.org/pdf/1209.0872#page=4) gives error O(X^(1/4+eta)h^(1/4))=o(e) up to X^(11/20), with eta<3epsilon/4. Above that split the elementary divisor hyperbola error O(sqrt(X)) is o(e). Integrating the derivative of the divisor main term across the window gives D=h(log U+2gamma)+o(e), since h²/X=o(e). Finally h=e+O(1), and U=p/6+O(e+1). Subtracting C from D proves the claimed constant. In particular replacing the prime p by the dyadic scale X in the logarithm would hide a true order-e term.

## Macroscopic fraction as a separate limit

The same exact floor identity also gives a nonconstant width profile when e/p→a∈(0,1/6). Put u=(1/3+a)/2, v=(1/3−a)/2. Then

    B_e/p → u log u − v log v − a log a + gamma a
             + ∫_0^a ({u/t}−{v/t}) dt.

For this limit use the divisor hyperbola directly for D. In the duplicate correction use a Riemann sum for the fractional parts after cutting off [0,t0]; on every compact interval away from zero they have only finitely many jump positions, and the omitted piece contributes O(t0). This is an exact local wheel profile, not a uniform prime-run law or a solution of the leading Gilbreath conjecture.