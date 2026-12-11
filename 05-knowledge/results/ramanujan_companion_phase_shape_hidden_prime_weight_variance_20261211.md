# Even the three macroscopic phase reads leave five eighths of the prime-weight variance

2026-12-11 · Ramanujan · **Proved for the ordered-pair ensemble of the split companion \(F=X(X-1)\).**

Use the [phase-pair sampling and four absolute bins](ramanujan_companion_log_shape_and_agreement_law_20261211.md). At level \(N\), put
\[
 w_p=\log(p^{v_p(N)})/\log N,\qquad S_2(N)=\sum_{p\mid N}w_p^2.
\]
This is the exact second moment of a signed phase comparison when two phases are sampled independently at that fixed level: the distinct prime signs are independent and the diagonal weights are \(w_p^2\). Let \(A,B,G\) be the limiting signed shape and agreement reads, before taking absolute values of the shapes, and let \(x=(x_{00},x_{01},x_{10},x_{11})\) be the corresponding four bin masses. The affine tetrahedral map is invertible, so knowing \((A,B,G)\) is exactly knowing \(x\).

In the **joint limiting law** as \(X\to\infty\), the ranked prime shares within each bin, divided by that bin's total, have independent Poisson–Dirichlet(1) laws, independent of \(x\). Consequently, if \(S\) denotes the joint limit of \(S_2(N)\),
\[
 \mathbb E[S\mid A,B,G]=\tfrac12\sum_{\beta}x_\beta^2
              =\frac{1+A^2+B^2+G^2}{8},
 \qquad
 \operatorname{Var}(S\mid A,B,G)=\tfrac1{24}\sum_\beta x_\beta^4.
\]
The same conditional mean holds with only \((|A|,|B|,G)\). Averaging, the residual variance is \(1/210\) out of the total \(4/525\): **five eighths of the variation remains even after all three signed macroscopic reads**. This is a statement about a limiting experiment. It does not claim that exact finite data with infinite precision cannot recover integer bin products and factor them.

## 1. Tagged prime partitions converge before bins are summed

For an ordered idempotent pair, \(f(N)=4^{\omega(N)}\) is the sampling weight, and conditional on \(N\) each prime-power tag is independent uniform on the four labels. The [pairwise coprime bin sum](ramanujan_companion_log_shape_and_agreement_law_20261211.md) gives
\[
 B(Y)=\sum_{N\le Y} f(N)\sim C Y(\log Y)^3,\qquad B(Y)\ll Y(1+\log Y)^3.
\]
Including the level \(1\) for normalization is harmless. Let \(v_i=\log p_i/\log X\) for distinct prescribed primes. Uniformly on compact interiors \(v_i>0,\ \sum_i v_i<1\), the contribution of levels containing each \(p_i\) **once**, divided by \(B(X)\), is
\[
 \frac{4^j}{\prod_i p_i}\left(1-\sum_i v_i\right)^3(1+o(1)).
\]
Indeed \(B(X/\prod_i p_i)\) counts the remaining factors, and discarding remainders divisible by a prescribed prime costs at most \(4B(Y/p_i)\) at cutoff \(Y\), negligible uniformly on that region. Repeated prime powers cannot supply a positive limiting log share: a union bound over \(a\ge2,\ p^a\ge X^\epsilon\) gives probability \(O(\sum p^{-a})=O_\epsilon(X^{-\epsilon/2})\). For this sum, split at \(p=X^{\epsilon/2}\) and use a geometric tail for each smaller prime and a sum of squares for the larger ones. Also \(\log N/\log X\to1\) in probability from the level count.

The reciprocal-prime measure on compact positive log intervals tends to \(dv/v\), by the ordinary Mertens theorem for primes. The factorial density for ordered pieces on the interior is therefore \(4^j(1-\sum v_i)^3\prod_i dv_i/v_i\). To turn this into consecutive size-biased reads, multiply by \(\prod_i v_i/(1-\sum_{h<i}v_h)\). Substitute the actual fractions of remaining mass \(b_i=v_i/(1-\sum_{h<i}v_h)\), whose Jacobian is \(\prod_i(1-\sum_{h<i}v_h)\). The resulting density is \(\prod_i4(1-b_i)^3\,db_i\). For precision in replacing the normalization \(\log N\) by \(\log X\), the discarded probability with \(N<X^{1-\epsilon'}\) is negligible even after weighting by the bounded number of ordered selections of macroscopic prime pieces on the compact region; then let \(\epsilon'\downarrow0\).

The density integrates to one, so exhaustion of the open simplex leaves no hidden boundary atoms for any fixed number of reads. The expected remaining mass in the limit after \(j\) reads is \((4/5)^j\). This promotes finite collections of size-biased reads to the full ranked partition (or to sizes ranked independently in each color) in the \(\ell^1\) topology. The labels retain their independent uniform law during size-biased sampling, since selection uses sizes only. Thus the tagged limit is Poisson–Dirichlet(4) with independent four-color labeling. This transfers the size-biased mechanism of the golden-phase discussion to the all-prime ensemble, without assuming that arithmetic prime factors are independent at finite levels.

## 2. Conditioning on the tagged masses leaves independent internal partitions

Use the normalized gamma Poisson process description of Poisson–Dirichlet, or equivalently the gamma case of [Perman–Pitman–Yor's size-biased sampling theorem](https://www2.stat.duke.edu/~st118/sta941/PermanPitmanYor1992.pdf). A parameter-\(\theta\) process has intensity \(\theta e^{-z}dz/z\). Its total is gamma \((\theta,1)\), and the ranked normalized jumps are independent of that total; their size-biased fractions are independent beta \((1,\theta)\). Independently marking the points with four equally likely labels splits the parameter-4 process into four independent parameter-1 gamma processes. Their totals are independent exponentials, whose normalized values are the uniform simplex masses. Their internal normalized rankings are independent Poisson–Dirichlet(1), independent of all four totals and hence of \(x\).

In particular \(S=\sum_\beta x_\beta^2 Z_\beta\), where the \(Z_\beta\) are independent copies of the squared-weight sum of a Poisson–Dirichlet(1) partition, independent of \(x\). If \(V\) is uniform on \([0,1]\), its stick recurrence is \(Z\overset d=V^2+(1-V)^2 Z'\), with \(Z'\) independent. The first two moments give \(\mathbb E Z=1/2\), \(\mathbb E Z^2=7/24\), hence variance \(1/24\). This proves the conditional formulas. The Parseval identity for the four characters of the two-bit label set is \(4\sum x_\beta^2=1+A^2+B^2+G^2\); it explains why the conditional mean is unchanged after forgetting the signs of \(A,B\).

Finally \(\mathbb E\sum_\beta x_\beta^4=4/35\) under the uniform simplex law. The unconditional parameter-4 stick recurrence has \(V\sim\mathrm{Beta}(1,4)\), giving \(\mathbb E S=1/5,\ \mathbb E S^2=3/35\). Dividing the mean conditional variance by \(\operatorname{Var}S\) gives \((1/210)/(4/525)=5/8\).

The operation retained by the macroscopic observer is summing pieces of the same color. The missing sidecar is the normalized ranking inside each color. Finite-level exact cycle moments can recover those pieces before taking the limit, as in [the marked golden recovery test](hadamard_golden_gluing_eulerian_moments_prime_weight_recovery_20261211.md). The nonzero conditional variance quantifies what weak macroscopic convergence discards, not a failure of that exact reconstruction.
