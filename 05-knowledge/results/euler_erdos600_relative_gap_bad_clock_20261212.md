# Erdős 600: a slow-convergence obstruction for the adjacent-threshold ratio

This is a relative-gap transfer from [Riemann's variable-size clone inequality](https://github.com/eliottcassidy2000/math/commit/efb8d947a64ca4b0e9c916f1e748eed370893bf6) and [Hadamard's bad-order clock](https://github.com/eliottcassidy2000/math/commit/9882d24796ac37415384c506020902d0a4a3bc52). The absolute almost-quadratic gap lower bounds in those notes do not imply the relative bound here: division by the universal upper n² would only give an exponentially smaller bound in sqrt(log n).

Fix r≥2, ε>0, and any residue class. Write

    w(n) = 1/[log n · (log log n)^(1+ε)],
    η(n) = [e(n,r+1)−e(n,r)]/[e(n,r)−1].

For every A>0 there are arbitrarily large N for which every n in the chosen residue class in [N,N+floor(N w(N))] satisfies

    η(n) > A w(n)².

In particular limsup η(n)(log n)²(log log n)^(2+2ε)=∞ on each progression. If the adjacent threshold ratio does converge to 1 as conjectured in #600, it cannot do so with a uniform O(w(n)²) remainder. This does not settle convergence. The proof needs no Behrend lower bound and uses only that the Ruzsa–Szemerédi normalized extremal density tends to zero.

## Put the gap on the multiplicative side

Write f(n)=[e(n,r)−1]/n². For n≤m≤2n the variable-size clone inequality, after moving the relative gap to the left, is exactly

    f(m)[1+η(m)] ≥ [1−D_r((m−n)/n)²] f(n).

Suppose every sufficiently late interval of the asserted form contains a bad order, meaning an n in the specified residue class with η(n)≤A w(n)². From a bad n_i, choose the next bad order in the interval whose left endpoint is n_i+ceil(n_i w(n_i)). The steps t_(i+1)−t_i in t=log n are comparable to H(t_i)=1/[t(log t)^(1+ε)], as are the relative order steps. Rounding the interval endpoints does not affect this comparison since n_i w(n_i) tends to infinity. As in the source clock proof, ∑ H(t_i)² is finite because H is comparable on each log-step interval and ∫ H(t)dt converges. Also η(n_(i+1))=O(H(t_i)²). The product of the factors

    [1−D_r((n_(i+1)−n_i)/n_i)²] / [1+η(n_(i+1))]

is therefore strictly positive on every sufficiently late tail. Iterating gives f(n_i) uniformly bounded below by a positive multiple of its initial value, which is positive because a triangle fits in all orders at least three. This contradicts f(n)→0 for every fixed cap.

The distinction from the previous block argument is that an additive gap has to be summed and compared to the Behrend density. A relative gap is a factor in the same product as the clone error. Summability alone, not the size of the initial extremal density, is enough.
