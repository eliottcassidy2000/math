# Read less: sharp Collatz suffix bounds from one running credit

2026-12-02. Exact extremal statement for parity cylinders, not a termination proof. This extends the [adaptive near-return packets](../collatz_adaptive_descent_packets_20261202/README.md) and complements [the inverse memory bound](../collatz_hereditary_inverse_signatures_20261202/README.md). The forward coefficient comparator is classical; see [Lagarias, Theorem C](https://web.williams.edu/Mathematics/sjmiller/public_html/355Sp24/addcomments/Lagarias_3x%2B1AndItsGeneralizations.pdf). [De Jesús's preprint](https://hexagonmath.org/pdf/2611.00459v4) uses odd-run estimates and restrictions on integer realizers. Here the new calculation optimizes over *all suffixes of a partially read prefix*; it does not claim to optimize over realizers subject to a separate numerical bound.

## The exact interval of uncertainty

Use T(n)=n/2 (even), (3n+1)/2 (odd). At time h keep just the number p of odd inputs so far, and the affine intercept B_h, where 2^h T^h(n)=3^p n+B_h. A prefix is active if no nonempty prefix of it has 3^p<2^h at its own \((p,h)\). Assume it is active. Fix a proposed total s≥p for the first coefficient crossing. Its only possible time is k=1+L_s, where L_i=floor(log_2(3^i)); use the bit length of 3^i to compute L_i exactly. For s=0 the possible word is just E. Define
\[
Q_0=0,\qquad Q_{i+1}=3Q_i+2^{L_i}.
\]
Among all compatible first-crossing continuations the exact minimum and maximum of the final intercept B_k are
\[
 B_{\min}=3^{s-p}B_h+2^h(3^{s-p}-2^{s-p}),\qquad
 B_{\max}=Q_s-3^{s-p}(Q_p-B_h).
\]
This gives the extremal interval, not a claim that every intermediate integer occurs. It also holds for s=p.

Proof: Let t_j be the zero-indexed time of the j-th odd input. The first crossing is an even step, so with s odds we have 2^{k-1}≤3^s<2^k. The j-th odd must arrive at time t_j≤L_{j-1}: otherwise the coefficient would already have crossed while the number of odds was j−1. Conversely, strictly increasing t_j with these bounds, followed by evens through k, give a first-crossing word. Indeed at each time up to the next odd input the prefix length is ≤L_j for the number j of odds currently present; after the last odd that remains true up to k−1. Each unfixed position has earliest possible value h+(j−p−1) and latest possible value L_{j−1}. Both extremal schedules are feasible simultaneously since h≤L_p and L_{i+1}−L_i≥1. The intercept is the sum of 3^{s-j}2^{t_j}, increasing in every t_j. Summing each extremal schedule gives the formulas. The ordinary parity-cylinder bijection realizes both schedules in positive integers, although not necessarily at the same starting integer.

Thus, conditional on crossing at odd count s, declare an exact descent as soon as (2^k−3^s)n>B_max, without reading the remaining parity bits. If (2^k−3^s)n≤B_min, no such continuation can descend *at that crossing*. Otherwise read another bit or pass the case to the exact comparison. The same applies over an independently certified range of s, by testing the bound over that range. An active prefix alone does not promise that a crossing ever occurs. In particular this is not an early termination oracle.

Example: for s=5, k=8, the global maximum is Q_5=319 and the deficit is 13. The old bound s3^{s−1}=405 would only guarantee descent for starts ≥32, while the exact unconstrained envelope gives ≥25. If the first three parities are odd, B_h=19 and Q_3=23, so the maximum falls to 283 and the guarantee is ≥22, still conditional on s=5.

## Inherit the credit, forget the word

Use the normalized credit C=(Q_p−B_h)/3^p and keep the position h and odd count p. An even moves only h; an odd at position h permanently earns
\[
\frac{2^{L_p}-2^h}{3^{p+1}}\ \ge 0
\]
before increasing p and h. A hypothetical first-crossing suffix cannot erase earned credit. At any proposed s, its maximal normalized correction is just Q_s/3^s−C; no list of run lengths or historical parities is needed. For example, the endpoint obstruction can be written (2^k/3^s−1)n≤Q_s/3^s−C. This is a prefix filter to combine with integer-size or residue bounds, not another orbit invariant to fit.

The unconditioned envelope is strictly sharper at linear scale. With alpha=log_2 3,
\[
Q_s/3^s=\frac13\sum_{i=0}^{s-1}2^{-\{i\alpha\}}
        =\frac{s}{6\log 2}+o(s).
\]
Indeed alpha is irrational by unique factorization and irrational rotation is equidistributed (each nonconstant Fourier average is a bounded geometric sum divided by s). The coefficient is about 0.24045, versus 1/3 for the termwise bound. This constant is optimal before accounting for integer height or for a prefix. The optimal word is the one that takes every remaining odd step as late as admissibility allows. A speculative way to go further is to prove a trade-off: a realizer can spend only so long close to that latest schedule without forcing its low binary residue, hence its minimum positive value, to exceed the adaptive cutoff. The affine envelope alone cannot give that trade-off.

## Why clean does not mean finite-state

Even the set of parity words that stop at the first *coefficient* crossing is not context-free. Intersect it with the regular language O^+E^+. The remaining words have s odd steps and e=floor(s(alpha−1))+1 even steps. By [Parikh's theorem](https://doi.org/10.1145/321356.321364), a context-free language would produce a semilinear set of pairs (s,e). An infinite semilinear set has a nonzero integer period in some linear component, hence contains a ray of integer multiples of that period. A vertical period contradicts unique e at each s; any other period forces a rational slope on the ray, whereas every unbounded sequence here has irrational limiting slope alpha−1. Thus a single finite stack grammar cannot even replace the coefficient comparator on all parity words. This says nothing against an arithmetic recurrence with a few unbounded integer registers, nor against a different proof of descent that avoids this language entirely.

Replay: node replay.js exhausts 4,403 first-crossing words through 12 odd inputs and checks both predicted extrema in 19,956 active-prefix/odd-count instances using exact integers.
