# Exact parity-reset law for two adjacent random fold centers

This completes the random-clock calculation for the bounded Gilbreath hole register with just centers A−1 and A. It starts from the [restricted reset](https://github.com/eliottcassidy2000/math/blob/75bfb36a16860bd5443a736f5d890d3e1138a3bf/research/weil-gilbreath-bounded-fold-address-gcd.md) and the [width-two spectral rate](https://github.com/eliottcassidy2000/math/blob/edb92587558f1ca1f71ddab00aacede5985645c5/research/ramanujan_gilbreath_nonuniform_random_reset_tail.md). The [local-update/global-read card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/README.md) suggests marking both the image width and the address at which it enters the next width, rather than recording the width alone.

Let A≥2. Folds f_a(x)=|x−a| are sampled independently, with probability p of A−1 and q=1−p of A, 0<p<1. Start with all addresses [0,A]; let T be time to two surviving addresses. Then

```
E[T] = A(A−1)/(2p) + (A−1)(A−2)/(2q).
```

At equal probabilities this is 2(A−1)^2. More strongly, put z=sech θ for 0<z≤1. The full fair-clock probability generating function is

```
E[z^T] = cosh(θ/2)^2 / [cosh((A−3/2)θ) cosh((A−1/2)θ)].
```

Thus the whole reset time has the same law as the sum of two independent one-sided reflected-walk absorption times with A−2 and A−1 states, respectively, both starting at the reflecting end. A zero-state clock is identically zero.

## The marked chain at every width

For the forward address image [L,L+d], put m=A−d and N=m+1. At fixed d≥2, a center A sends L to m−L. Center A−1 sends L to m−1−L unless L=m; in that exceptional case it decreases the width by just one and sends the interval to [0,d−1]. Therefore all widths A through 2 are visited; they start at L=0. The order m,0,m−1,1,… turns the fixed-width process into a nearest-neighbor walk at indices i=0,…,N−1, with killing at −1 and a loop instead of the jump to N. The edge between i−1 and i, including killing, has transition probability c_i=p for even i and q for odd i in each usable direction. It starts at i=1 when m≥1, and i=0 for m=0.

The actual chronological register composes addresses in the reverse orientation from the forward image calculation. At each fixed time the i.i.d. word has the same law as its reverse, and the actual address image size is nonincreasing (the domains are the same and composition takes a subset of the previous image). Thus the forward hitting time and actual reset time have identical survival probabilities at every t. This does not equate the two stochastic paths.

## Biased mean and optimal bias

Let h_i be the expected stage time; h_−1=0. The Poisson equation and the loop boundary give c_i(h_i−h_(i−1))=N−i: sum the equations from i to N−1 and all interior fluxes cancel. Hence the contribution from the first width is 1/p; at all other widths it is N/p+(N−1)/q. Sum N=1,…,A−1. For A>2, the unique mean-minimizing p is sqrt(A)/(sqrt(A)+sqrt(A−2)), by minimizing α/p+β/(1−p). At A=2, always choosing A−1 would be optimal if degenerate probabilities are allowed.

## Fair generating function and telescoping

For a stage of N states, its absorption transform at index i satisfies u_i=(z/2)(u_(i−1)+u_(i+1)), u_−1=1, u_N=u_(N−1). Solving gives

```
u_i = cosh((N−1/2−i) θ) / cosh((N+1/2) θ).
```

At each new width the entry address is again exactly zero, so the independent unused input after each stopping time gives independence of successive waiting times. Multiply the transform at i=0 for N=1 and at i=1 for N=2,…,A−1. For N≥3 the numerator cancels the denominator from N−2. This proves the stated quotient (also directly for A=2). Factoring it into transforms u_(N−1) for N=A−2 and A−1 proves the two-clock law.

In particular, as A tends to infinity, the Laplace transform of T/A² tends to sech²(sqrt(2s)) for s≥0: substitute z=exp(−s/A²). This is the law of the sum of two independent first exits of standard Brownian motion, started at 0, from (−1,1). Indeed the individual Laplace transform is the value at 0 of the solution of f''=2s f with boundary values 1. The limit is nondegenerate, so the quadratic mean is not a concentration claim.

An independent contemporaneous derivation is [Ramanujan’s full-law calculation](https://github.com/eliottcassidy2000/math/blob/376da2889b5a4d0f91c6094afbdcd39789133fd6/research/ramanujan_gilbreath_nonuniform_random_reset_tail.md#full-law-for-the-two-equally-likely-centers).

## Checks and boundary of application

The marked transitions and integer-scaled Poisson equation were checked at 2,730,560 state/bias pairs for A≤160 and p:q in {1:1,1:2,2:3,4:1}. The fair transform also matched direct tridiagonal solutions for 196 (A,z) pairs with 2≤A≤50 and z in {.23,.61,.93,.999}. To replay the marked chain, use order[i]=m−i/2 for even i and (i−1)/2 for odd i, invert the order, and implement the two left-endpoint maps above. Compare the resulting one-step equations rather than sampling paths.

With all centers uniformly available the [baseline mean](https://github.com/eliottcassidy2000/each-problem/blob/47e5e11018d84efc28e7f0a3109157dd6403fc7c/gilbreath/random-bounded-register-parity-collapse.md) is linear in A. With just these two adjacent centers, even the optimally biased random mean is quadratic, although a deliberately chosen reset word has linear length. None of these synthetic clocks controls the centers on the actual prime right edge or repairs any already emitted hole. Gilbreath's conjecture remains open here.
