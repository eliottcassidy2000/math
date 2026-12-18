# Summing rare digit itineraries improves the fixed-histogram CRT range

This sharpens the modulus range of the [fixed-histogram and exact-suffix CRT lemma](https://github.com/eliottcassidy2000/math/blob/fbf4449433855ead2fcb53d17de1c1c1c9e1bd66/research/hardy-littlewood-fixed-digit-histograms-marked-crt.md). Keep base b fixed and let the k variable consecutive digits be uniformly permuted from a fixed multiset containing at least δk copies each of 0 and 1. Any suffix is fixed. For (m,b)=1 put g=gcd(m,b−1), M=m/g and L=ceil(log_b M)+2 when M>1. Let T=floor((k−1)/L). On the forced coset modulo g,
     
    Pr(N=a mod m) = (g/m)(1+O((1+C exp(−cT))^L−1)),
     
where C,c depend only on b and δ. All other probabilities vanish. If M=1 the forced residue is deterministic. In particular the relative error is o(1) uniformly for **m≤exp(c₀ k/log k)** with c₀ sufficiently small. In that range it is O(k^(−A)) for any fixed A by reducing c₀. This improves the exp(c√k) range for integer-carrier wheel counts, including the two distinct marked prime powers when their combined modulus with the wheel fits. It does not supply prime-weighted estimates. For comparison, [Mauduit–Rivat's prime digit-sum result](https://annals.math.princeton.edu/2010/171-3/p04) uses analytic estimates for primes; the sampling here imposes no primality and fixes the whole histogram, not only its sum.

## 1. Charge the observer per active pair

For a character h modulo m the adjacent 0/1 swap phases are h(b−1)b^(r+i)/m, where r is suffix length. Let n(h) be the number, among k−1 positions i, whose phase is at distance at least ε=1/(2(b+1)) from an integer. The same swap proof gives |E e_m(hN)|≤exp(−c n(h)): select a nonadjacent subset of at least half the active positions, and truncate to floor(δk/4) pairs. When k is sufficiently large this still keeps a constant fraction of n(h). As the unordered pairs are exposed, each has conditional probability bounded below in terms of δ of containing 0 and 1, and then randomizing its order contracts by at least the fixed factor cos(πε). Bounded k can be absorbed into the implicit constant.

The digit sum controls characters with zero initial swap phase. For all others put x=h(b−1)b^r/m mod 1; x runs over the nonzero M-grid points, each g times. Fourier inversion and normalization by g/m thus give relative error at most Σ_(x≠0) exp(−c n(x)). The gain is to sum this bound without charging M times the worst possible value.

## 2. One length-L block has few sparse itineraries

Use centered representatives y_i∈[−1/2,1/2) for b^i x modulo 1 in a block of L positions. Let n_L be the number with |y_i|≥ε. Every jump D_i=b y_i−y_(i+1) is an integer from a bounded alphabet; if both endpoints are inactive the jump is zero, by the choice of ε. For a fixed active set of j positions there are therefore at most C^j possible jump strings, since at most 2j transitions touch that set. A given jump string determines the initial representative within a half-open interval of length b^(1−L)<1/M from the range of the last representative. Thus it identifies at most one grid point. The all-inactive string can only represent the zero point, which is omitted. Consequently the number with n_L=j is at most binomial(L,j) C^j, and
     
    Σ_(x≠0) exp(−c T n_L(x)) ≤ (1+C exp(−cT))^L−1.
     
The argument uses the named sequence of centered jumps, not merely the number of good positions in the longest possible run. This is the same proof distinction as in the [marked-read atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), and the local invariant pairs naturally with the [exact histogram/carry dictionary](https://github.com/eliottcassidy2000/math/blob/553dd1014cab558bf86b8a072a21570b11cf13b1/05-knowledge/results/radix_carry_moments_and_tournament_orbit_dictionary_20261205/README.md).

## 3. Hölder, not independence between blocks

Use T disjoint full blocks of L phase positions and discard the remainder. Their starting points are b^(jL)x, each a permutation of the nonzero M-grid. Hölder with T equal exponents gives
     
    Σ_(x≠0) Π_(0≤j<T) exp(−c n_L(b^(jL)x))
          ≤ Π_(0≤j<T) (Σ_(x≠0) exp(−c T n_L(b^(jL)x)))^(1/T)
          = Σ_(x≠0) exp(−c T n_L(x)).
     
For T=0 use the trivial bound M−1, which also fits by increasing C. This proves the claimed estimate. No uniformity of the orbit in successive blocks is required; permutation of the grid suffices. At log m≤c₀ k/log k, T is at least a sufficiently large multiple of log k and L≤O(k), giving the polynomial relative error. The original two marked radices and twin-wheel exclusions can now be imposed in a single coset throughout this larger modulus range. The substantially larger middle-radix band and the actual twin-prime arithmetic remain open.

AI-assisted research.
