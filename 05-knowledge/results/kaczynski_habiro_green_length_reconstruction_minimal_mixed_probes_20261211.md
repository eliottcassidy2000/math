# Minimal mixed length probes recover the entire cyclic-surface comparison

[Euler's cyclic-surface Green law] (seminar message 1796962156.856939) and [Hadamard's all-weight extension](https://github.com/eliottcassidy2000/math/commit/ea15aa3982537df8db27e51058227bb81ec49df0) give a quadratic length. It can be inverted using only those directions the two axis intercepts miss. This is an exact ordinary toric comparison test, not a calculation on the genuine Habiro chart.

On 1/d(1,q), write the r primitive HJ gaps as (h_i,-t_i) in order of decreasing h and increasing t, and let n_i count them in the Newton chain of an unknown product of weight modules. The product can have any total weight. Its two marked axis intercepts are

    A = sum_i h_i n_i,    B = sum_i t_i n_i.

With A and B available, exactly r-2 independent linear mixed increments are necessary and sufficient to recover the whole Newton chain for r>=2 (when r=1, the intercept already suffices). With a known bound on A, the entire missing packet can instead be encoded in one sufficiently large context. The claim of minimality is for fixed linear mixed-increment readouts, not for arbitrary nonlinear experiments that additionally use the raw quadratic length.

## Constructing and reading the probes

Use K_ij=min(h_i t_j,h_j t_i); this is the discrete Brownian kernel conjugated by diag(h_i). For a chosen interior type j, take d copies of the weight-h_j module. This individual module has a single HJ gap of type j, by the greedy theorem, and the d-copy context has total weight zero and gap count s=d e_j. If L_w(n) is the quotient length in weight w, Hadamard's strip formula gives the exact identity

    L_w(n+s) - L_w(n) - L_0(s) = n^T K s / d.

The individual linear boundary terms and the same-weight module correction cancel. Our probe reads (K n)_j, not just an inequality. At the two endpoints no probes are needed: (K n)_1=t_1 A and (K n)_r=h_r B. Thus the r-2 interior coordinate increments give the whole vector K n.

For an explicit decoder, let x_j=t_j/h_j and y_j=(K n)_j/h_j, with x_0=y_0=0. Then

    (y_j-y_(j-1))/(x_j-x_(j-1)) = sum_{k>=j} h_k n_k.

Successive subtraction and division by h_j recover each integer n_j; the slope after the last point is zero. Since the Newton chain is obtained by sorting these primitive gaps, the chain and its exact ideal or same-weight image are recovered. We do not recover the particular factorization into input weight modules, which need not be identifiable from the image.

For the lower bound on linear increments, take any fewer than r-2 fixed rational probe rows, together with the two intercepts. There is a nonzero rational null direction, which can be scaled to an integral vector divisible by d coordinatewise. Choose a sufficiently positive vector of counts, also divisible by d, and perturb it by this direction. Both count vectors are realized by products of the single-gap modules in multiples of d, so their total weights are zero. They give the same intercepts and all the proposed mixed increments, but have distinct gap multisets. This proves sharpness without using an artificial continuous count vector.

## One packed integer when the height is bounded

If A<=A_max, then sum n_i<=A_max and each entry of K n is at most d^2 A_max. Choose an integer base R>d^2 A_max. Append d R^(j-2) copies of the single-gap module h_j at every interior j. The one mixed increment is

    sum_{j=2}^{r-1} R^(j-2) (K n)_j.

Its base-R digits are exactly the interior probe rows. The two intercepts and the explicit slope decoder finish the reconstruction. The price of the single comparison is a longer known context; there is no unconditional one-small-probe claim. Unlike valuation closure in [higher dimension](./kaczynski_habiro_non_normal_diagonal_pairing_valuation_blindness_20261211.md), this decoder gives the actual exact product image in a cyclic quotient surface.

Archive cross-checks: the [2-and-3 Vandermonde extraction](https://github.com/eliottcassidy2000/math/commit/b5972508ee48a462691034f18b8cace290934ded) suggested recovering the coefficients by explicit control probes; the [factorial-basis staircase](https://github.com/eliottcassidy2000/math/commit/fe6af725553867e04feaa5405223b201c01683fd) suggested taking successive differences of nested counts; the [Z7 Gram certificate](https://github.com/eliottcassidy2000/math/commit/a86b99f92383631a68ba378c4b4142ffcd143180) suggested separating the invertible kernel from the measurement budget.
