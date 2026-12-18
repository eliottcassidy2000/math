# One signed pooled carry forecast suffices in logarithmic windows

The [pointwise nested-prefix theorem](https://github.com/eliottcassidy2000/math/blob/5f76d28751ff140d22e8ba32d2abf80f328b0b66/research/hardy-littlewood-nested-prefix-ratio-power-width.md) requires two qualitative actual forecasts at every scale. [Euler's subpower estimate](https://github.com/eliottcassidy2000/math/blob/0e6d8459306f46666c077c6ecce3ff2192eb66c7/research/hardy-littlewood-subpower-short-window-carry-normalization.md) retains all middle carry depths and controls the loss pointwise when the logarithmic width is sufficiently large. We can go substantially thinner if the forecasts themselves are pooled: all-depth carry loss is small *on average* even in a logarithmic-width observation window, and **one signed pool** of the two early addresses is enough. This is a reduction to actual prime forecasts and does not prove them.

## Setup and a single signed pooled test

Fix an admissible k-prime pattern, its marked center n+c distinct from all its prime offsets, and its expected cumulative count V(x)=S∫₂^x du/(log u)^k. Put A(x) for the actual cumulative count, a(t)=A(e^t)/V(e^t) and fix 0<α<1. Work with window length H(x)=(log x)^M for any fixed M>0, or H(x)=exp((log x)^γ) with 0<γ<1. Both are unbounded, satisfy H(x)=o(x), H'(x)=o(1), and vary by only 1+o(1) from H(X) on bounded multiplicative intervals. Write

    m(t) = [A(x)−A(x−H(x))]/[V(x)−V(x−H(x))],    x=e^t.

Take Y=exp(√t). Let m_c(t) be the actual middle-depth carry weight in (x−H(x),x], with Y<ℓ≤x/Y, divided by t[V(x)−V(x−H(x))]. Define a_c,j(t) as the middle-depth prefix carry sum up to u=x^(α^j), with Y<ℓ≤u/Y, divided by (log u)V(u). The earlier [global carry theorem](https://github.com/eliottcassidy2000/math/blob/6275632ce20662b6c5e56a9c00dabf5076a1137d/research/hardy-littlewood-middle-carry-arbitrary-prime-tuples.md) proves uniformly a_c,j(t)=a(α^j t)+O(t^(−1/2)), for j=1,2.

**Equivalent pooled forecast.** For every fixed ℓ>0, suppose

    ∫_(T)^(T+ℓ) [ (a_c,1(t)+a_c,2(t)) m_c(t)/2 −1] dt  →  0    as T→∞.

This is one signed pooled test on the sum of two products of actual carry sums. Absolute errors, pointwise forecasts, and independence of carries are not assumed. Then A(x)∼V(x); conversely that cumulative asymptotic implies this one forecast. In the twin case the forecast is therefore equivalent to the normalized Hardy–Littlewood triangle deficit. Any two fixed positive pooling coefficients summing to one work as well. It is enough to test two fixed logarithmic lengths with irrational ratio, for example 1 and √2. Indeed any translated weak limit of the signed error measure then has zero convolution with the indicators of both lengths. Differentiating these convolution identities in the sense of distributions makes it periodic with both periods. A locally finite measure invariant under a dense subgroup is translation invariant; its constant Lebesgue density must be zero. Pooled forecasts at these narrow observation widths still remain assumptions.

## Projection and short-window integration

On any bounded multiplicative interval x∈[X,CX], both H and t are comparable to their values at X. Every admissible tuple start n is in the late window for x in a set of length at most O(H(X)), since x≥n and x−n≤H(x). To bound the omitted middle-carry mass, dominate all these omissions by one global omission: small radices ℓ≤max_{x∈[X,CX]}Y(x), or large radices ℓ> X/max Y(x). Enlarge the global cutoff parameter by the fixed factor C to cover the large-radix endpoint when applying the cumulative theorem at CX. The omitted weights are nonnegative, and their total for all tuple starts n≤CX is O(X logY/(log X)^k) by the endpoint estimates in that theorem. Averaging the loss in dx/x and dividing by t·[V(x)−V(x−H(x))]≍H(X)/(log X)^(k−1) gives O(logY/logX)=O(t^(−1/2)). Replacing log(n+c) by t causes only O((H(x)+1)/x) error per late hit. Hence on every bounded translated t interval

    ||m_c−m||_(L¹)=O(t^(−1/2)),       ||m||_(L¹)=O(1).

The second bound follows separately by Fubini and the cumulative upper sieve: each normalized hit contributes ≪(log X)^k/X after integration. This averaging step does not need a sieve on intervals as short as H. In particular it is independent of the pointwise subpower cutoff.

There is also an exact limiting identity of measures. For any fixed compactly supported C¹ test φ on the translated log coordinate s=t−T,

    ∫ φ(s) m(T+s) ds
      = ∫ φ(s) (d a(T+s)+a(T+s) ds) + o(1).

To see it, a tuple at n enters the late window at x=n and leaves at the unique solution x−H(x)=n; the length between is H(n)(1+o(1)) by H'=o(1) and local comparability. The weight in dx for each included atom is φ(log x−T)/[x(V(x)−V(x−H(x)))]. Its integral is therefore φ(log n−T)/(n V'(n)) + o(1)/(n V'(n)), uniformly on the multiplicative support, including at test endpoints by uniform continuity. Sum the errors using the cumulative upper sieve. Since nV'(n)/V(n)→1, the resulting measure is dA(e^t)/V(e^t)+o(1), which is d a(t)+a(t)d t+o(1) by the product rule and the same ratio. This verifies the identity without differentiating a noisy count.

## Why one pool with two addresses works

The global upper sieve gives bounded a. On bounded ranges of t, a(t) is asymptotically equicontinuous uniformly under translation: the localized upper sieve on an interval enlarged if necessary to length x^(1/2) gives

    |a(t+h)−a(t)| ≪ |h|+o(1),    |h|≤1.

Indeed the count of tuples in a length-U interval with U≥√x is O(U/(log x)^k), and relative variation of V over a multiplicative step h is O(|h|). Thus translations at times tending to infinity admit subsequences converging on compact sets to bounded nonnegative Lipschitz functions. The small jumps of a do not affect this conclusion.

Let T_i→∞ and extract simultaneous compact limits f_j(s)=lim a(α^j(T_i+s)) for j=0,1,2,3, with f_j measured in the same coordinate s. The measures m(T_i+s) ds converge weakly to μ=d f₀+f₀ ds. The signed forecast gives

    (f₁+f₂) μ / 2 = ds.

Replacing carries by unmarked counts costs o(1) in L¹ on each compact, and signed interval tests extend to smooth tests by bounded total variation. The same equation centered at αT_i with its coordinate rescaled back to s gives

    (f₂+f₃)(f₁'/α+f₁)/2 = 1   a.e.

Bound a by K at large times. The first equation forces f₀'+f₀≥1/K almost everywhere for any sequence. Each f₀ exists and is bounded on the entire real line, so integrate the differential inequality from arbitrarily far left to get f₀≥1/K. Thus the lower limit m_* of a is positive. Write M_* for its upper limit. All the limiting functions take values in [m_*,M_*]. The first differential identity now gives 1/M_*≤f₀'+f₀≤1/m_*; integrate again to get m_*≥1/M_* and M_*≤1/m_*. Hence m_* M_*=1.

Take a translated sequence attaining the upper limit, so f₀(0)=M_*. The upper differential inequality f₀'+f₀≤M_* forces f₀(s)=M_* for all s≤0: integrate from any s≤0 to 0 and use f₀(s)≤M_*. Its equation makes f₁(s)=f₂(s)=m_* there, since their average is exactly m_* and they cannot be smaller. But the equation centered one step back now requires (f₂+f₃)/2=1/m_*=M_* on the same half-line. Since f₂=m_* and f₃≤M_*, this is impossible unless M_*=m_*=1. Therefore a→1. For two unequal positive weights the same argument applies to their weighted average. Conversely if a→1, the weak measure identity gives m→ds in translated windows, the two early factors tend uniformly to one, and the L¹ carry transfer gives the signed pooled forecast.

## One early address really is weaker

The one-address analogue has an abstract hostile even with a nondecreasing count. Fix η≠0 and set a(t)=exp(η sin(π log(t)/log(α))) for large t, then put A(x)=V(x)a(log x). The product a(t)a(α t) is identically one, while a does not converge. Since a'(t)=O(1/t), A is eventually increasing and its local normalized read for H=o(x) is a(t)+o(1), uniformly at large x. Thus the one-address signed forecast passes. If M>k, one can take floor(A), since the two rounding errors are o(V(x)−V(x−H(x))). This is a monotone integer-count hostile, not a proposed prime pattern.

## Scope

The all-depth middle log projection is harmless **on average** at logarithmic widths (log X)^M for every fixed M>0. The extra data required are the one signed translated-interval forecast above, pooling two early addresses on actual prime tuples. A single qualitative cumulative prime asymptotic does not give arbitrary local prime-window asymptotics, but none is assumed here. This criterion separates normalization loss, short-window prime information, and the exact recovery step.
