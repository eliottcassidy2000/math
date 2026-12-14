# An attained spectral edge suffices for a linear anchored prime mismatch

Let χ be the real primitive character modulo 4 and β=sup Re ρ over the nontrivial zeros of L(s,χ). **If the supremum is attained by some zero**, there is a constant C such that every integral shift P≥1 of the anchored odd-prime half-gap parity tape disagrees within CP places. This includes RH for χ but also allows off-critical zeros with an attained right edge, even with infinitely many zeros approaching it from the left. No independence of ordinates, uniform gap below β, or RH for ζ is assumed. It excludes every sufficiently late height-five wall arrival under this weaker spectral alternative, via the [short-interval timing bound](https://github.com/eliottcassidy2000/math/blob/7a1b4db1d2cfa2ef68979b90430b6214f276d9a6/research/ramanujan_gilbreath_height_five_white_blackout_short_intervals.md). The remaining analytic case is a nonattained supremum; this is not an unconditional mismatch bound.

The argument uses the [prime-rank transference for the RH case](https://github.com/eliottcassidy2000/math/blob/17e3608a26faafc13c4d423cc9b1b8736ad96faa/research/gilbreath_mod4_rh_linear_dyadic_mismatch_20261214.md), but uses a persistent frequency rather than reliance on a nonzero mean from prime squares. Keeping a marked spectral coefficient is the analytic counterpart of keeping a signed carry instead of only its ordinary count.

## 1. Uniform local norm and a persistent spectral mark

Write A(x)=sum_(p≤x)χ(p) and E(y)=e^(−β y)y A(e^y). Under the stated attainment hypothesis the functional equation and absence of Re ρ=1 give 1/2≤β<1. The Dirichlet explicit formula (e.g. [Rubinstein–Sarnak, §2](https://personal.math.ubc.ca/~gerg/teaching/592-Fall2018/papers/1994.Rubinstein.pdf#page=6)) gives the following locally in L², on translates of a unit interval with y large:
 
    E(y) = −sum_ρ e^((ρ−β)y)/ρ − 1[β=1/2] + o(1).

Here is the norm justification, including zeros on other lines. In a translated unit chart y=a+u the coefficients have modulus at most 1/|ρ| for a≥0. On a fixed smooth majorant in u, cross-terms of ordinates in different unit bins have decay O((1+|γ−γ'|)^−2) by integration by parts; the real exponential factors and the needed derivatives are uniformly bounded on the support. Cauchy–Schwarz and summation over bin separation bound the square-norm of the tail by a constant times the sum, over tail bins, of the squared sums of 1/|ρ| within each bin. The usual unit-bin zero count O(log(2+|γ|)) makes this summable. Thus the zero series has uniformly small local L² tails independently of a, agrees with the distributional explicit formula (or differentiate its integrated version), and has bounded local L² norm. Removing prime powers contributes exactly the displayed constant when β=1/2: the square sum is asymptotic to e^(y/2) by the ordinary PNT; all higher powers are smaller. For β>1/2 even the square term decays. Partial summation from the prime log-weighted sum to y A(e^y) changes the normalized value by o(1). Indeed partitioning its integral into unit log intervals, the bounded local L² norm supplies O(1/y) by exponential damping backwards over those intervals, with the initial part exponentially small.

Let F(y) be the series from the zeros with real part β only, with the same negative coefficient signs and the same possible constant. Local L² distance from E to F on [a,a+1] tends to zero as a→∞: truncate first with the uniform tail estimate, then every discarded off-line term of the finite truncation tends to zero. In particular no spectral gap below β is needed.

Some nonzero frequency γ_* occurs on the edge. For β>1/2 this follows because χ is the alternating odd reciprocal Dirichlet beta series, which is positive on the positive real axis, and there is a zero attaining β. For β=1/2 all zeros lie there by symmetry, and there are nonreal zeros. Pick its combined Fourier coefficient c_* = −mult(β+iγ_*)/(β+iγ_*), which cannot vanish. Choose a nonnegative smooth compactly supported window on (0,1) of integral one. Average F(y)e^(−iγ_* y) with its scaled translate of width W: the matching coefficient contributes precisely c_* (translation does not alter it), other terms of a fixed finite truncation become smaller uniformly in the center as W grows, and the tail is uniformly small by the local L² bound and the O(1/W) weight. First choose the tail, then W, then take a large enough center for E−F. This gives constants W,c>0 with

    integral over [a,a+W] of |E(y)| dy ≥ cW

for all sufficiently large a. By partitioning it implies an absolute-mean lower bound on every sufficiently long logarithmic interval. No sign or monotonicity of the mean is required.

## 2. Sampling at actual prime ranks

Uniform local L² gives integral_[X,3X] |A(x)|² dx ≪ X^(2β+1)/(log X)². Thicken each prime in [X,2X] to the right by H=floor(X^(1/3)). The value of A changes by at most H+1 there, and each point is covered O(H/log X) times by the unconditional Brun–Titchmarsh upper bound. Averaging over each interval, then summing with the overlap bound, gives

    sum_(X≤p≤2X) |A(p)|² ≪ X^(2β+1)/(log X)^3.

The squared H contribution is O(X H²/log X), smaller because β≥1/2. With S(n)=sum of the first n odd-prime signs, summing dyadic intervals and using p_n~n log n gives

    sum_(n≤U) |S(n)|² ≪ U^(2β+1)(log(2U))^(2β−2).              (1)

The reverse transfer uses the unconditional [Saffari–Vaughan short-interval mean-square estimate, Lemma 5](https://www.numdam.org/articles/10.5802/aif.649/) as in the rank proof: for all but o(X) starting points in [X,2X], there are ≫H/log X primes within H. Average A over those primes, costing H+1, then integrate (each prime belongs to ≤H starting positions). Cauchy–Schwarz and the local L² bound absorb the exceptional set. In detail, with U=X/log X and some absolute 0<c<C, the result is

    integral_[log X, log 2X] |E(y)| dy
    ≪ (log U)^(1−β) U^(−β) [U^−1 sum_(cU≤n≤CU) |S(n)|] + o(1).   (2)

The H contribution tends to zero because β≥1/2.

## 3. Periodicity contradicts the persistent coefficient

If the half-gap bits repeat by P then the prime signs repeat by Q=2P on the corresponding prefix (each period of bits multiplies the signs by the same ±1). Suppose such a sign prefix reaches N=B³Q, for a large fixed integer B. Let m=S(Q)/Q. On the whole prefix S(n)=mn+R(n mod Q). Compare two rank blocks separated by D=Q floor(N/(4Q)), so S(n+D)−S(n)=Dm for D≤n<2D. By (1),

    |m| ≪ N^(β−1)(log N)^(β−1),
    sum_(0≤r<Q) |R(r)|² ≪ Q^(2β+1)(log Q)^(2β−2).

On buffered intervals of ranks at scale U≥Q this bounds the average of |S(n)| by O(|m|U+Q^β(log Q)^(β−1)), by breaking into periods and using Cauchy–Schwarz. Apply (2) to the real window from the prime at rank BQ to the one at rank B²Q, with dyadic buffers. For B fixed and Q→∞ the normalizing logarithms are asymptotically equal, and the scaled terms are bounded by constants times (U/N)^(1−β)+(Q/U)^β, hence ≪B^(−min(β,1−β)). All buffers stay below N for large B. Over O(log B) scales this gives integral O(B^(−min(β,1−β)) log B)+o(1). The fixed-window spectral lower bound gives ≫log B for sufficiently large B. Contradiction.

The finitely many bounded shifts can be absorbed into C. For each such shift, exact periodicity on the infinite sign tape would have mean zero by the PNT in classes mod 4 and hence bounded S(n), contradicting the same spectral lower bound. This completes the claim. Its exact unresolved alternative is a spectral edge approached only at unbounded heights, where the uniform tails alone do not supply any persistent coefficient.
