# The prime-read Hamilton count on universal circles has Gaussian fluctuations

The [even-forest expansion](./chord-prime-hamilton-fourier-even-forests.md) computes the variance over the read primes. It also gives a limit law: for any sequence of full-squareclass-rank circles, one for each number m of named vertices, the iterated limit (first prime density for the fixed circle, then m→∞) satisfies

    sqrt(m/2) · (H/(m!/2^(m−1)) − 1)  →  standard normal in distribution.

No uniform prime cutoff as a function of m or radius is asserted.

## Reduction to the signed wedges

At fixed m the prime-density distribution is exactly the distribution of independent symmetric signs X_e on the tournament edges, by the full squareclass rank and the fixed-progression density argument in the linked proof. In the normalized even-forest expansion, a two-edge path has coefficient σ(F)·2/[m(m−1)], with σ(F)=±1. Let W be the sum of all its signed two-edge monomials, over the m binom(m−1,2) wedges. The wedges are distinct Fourier monomials and hence orthogonal; Var(W)=m binom(m−1,2). The linked variance estimate bounds the normalized contribution of forests with at least four edges by O(m^−2) in squared L² norm. After multiplying by sqrt(m/2), that remainder tends to zero in L². So only W/√Var(W) needs a limit law.

## Why connected higher cumulants disappear

For a fixed r≥3 expand the r-th cumulant of W by multilinearity, giving ordered r-tuples of wedges (repetitions allowed). A joint cumulant vanishes if the tuple splits into independent groups; in particular its overlap graph, with two wedges linked when they share an edge variable, must be connected. Also each sign variable must occur an even number of times overall. Otherwise in every term of the joint cumulant's partition formula at least one moment factor contains that sign an odd number of times and vanishes.

There are exactly 2r sign occurrences, so the union of any contributing tuple contains at most r distinct edges. Its graph on the ORIGINAL vertices is connected, because individual wedges are connected and the wedge overlap graph links them by shared edges. It therefore has at most r+1 original vertices. For fixed r there are only O_r(1) unlabeled ordered configurations on that many vertices and each joint cumulant is bounded by a constant depending only on r (each moment of signed monomials is at most one in magnitude). Thus the cumulant is O_r(m^(r+1)). Dividing by Var(W)^(r/2) gives O_r(m^(1−r/2))→0. The first cumulant is zero, the second is one. The moment–cumulant formula and the method of moments (the normal law is moment-determinate) give the result for W; the vanishing remainder completes the proof.

Thus the relative fluctuations are of size sqrt(2/m), with a Gaussian limit. This says how frequently typical Hamilton counts occur in the universal prime-read model; it supplies neither a local limit theorem at individual integers nor a selector for the Chan–Pak spectrum.
