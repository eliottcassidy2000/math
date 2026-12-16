# A Collatz coefficient survivor must grow superlinearly, with a logarithmic correction

The [bounded drift strip exclusion](https://github.com/eliottcassidy2000/math/blob/879180792ab66870f141cb40ff537ea045121731/research/collatz-narrow-boundary-strip-exact-entropy.md) and [logarithmic drift result](https://github.com/eliottcassidy2000/math/blob/31d22086f81fa009b77e9a516ededcf80cc199f4/research/collatz-survivors-must-build-logarithmic-drift.md) count residue classes allowed in sliding windows. Here the *same orbit* gives an average window constraint with no loss for the worst drift between two endpoints. Counting the total excess odd bits, rather than only the number of qualifying windows, also retains the binomial square-root factor.

Let α=log₃2 and H=H₂(α)=0.949955527188… . Assume a positive seed n has no contracting coefficient prefix: with B_i counting odd shortcuts among the first i steps, B_i≥αi for all i. Write X_T=max_{0≤i<T}T^i(n) (the superscript denotes iteration of the shortcut map) and D*_T=max_{0≤i<T} log₂(3^{B_i}/2^i). Then for all sufficiently large T,

    X_T ≥ c T^(1/H) (log₂ T)^(1/(2H)),
    D*_T ≥ (1/H−1) log₂ T + (1/(2H)) log₂ log₂ T − O_n(1).

Here 1/H−1=0.052680858608… . In particular a bounded nonnegative strip is impossible, and the running log drift must exceed (log₂ T)/19 for all sufficiently large T. These are necessary conditions on a coefficient survivor, not a proof that none exists.

## Proof

First, the orbit has no repeated vertex. Repetition would give a positive periodic cycle. Its affine return has nonnegative additive term and, unless all its steps are even, that term is positive; in either case a positive fixed point requires a multiplier below one (an all-even return cannot fix a positive point anyway). Repeating the cycle would eventually produce a contracting prefix.

Take k=ceil(log₂ X_T). Each integer between 1 and X_T has a distinct residue modulo 2^k, including when X_T=2^k. Consequently the first T vertices give distinct length-k parity words. Let W_i=B_{i+k}−B_i be the weight of the word at vertex i. Summing the *overlapping* windows by columns gives the exact identity

    Σ_{i<T} W_i = Σ_{j<k}(B_{T+j}−B_j)
               ≥ αkT − (1−α)k(k−1)/2.

If k²>T/2, X_T already exceeds the claimed lower bound for large T. Otherwise the sum of the positive excesses (W_i−αk+1)_+ is at least T/2. Since the words are distinct,

    T/2 ≤ Σ_{j>αk−1} (j−αk+1) binomial(k,j)
        ≤ C · 2^(Hk) / √k.

For the last inequality start at the first integer j>αk−1. Stirling gives O(2^(Hk)/√k) there, and for all sufficiently large k the ratio of successive binomial coefficients above that point is at most a fixed ρ<1 because α>1/2. The linear weight merely multiplies a summable geometric tail. Since k≥log₂ T by distinctness and 2^k≤2X_T, this yields the first assertion, including the positive logarithmic power.

For the second, put p_i=3^{B_i}/2^i≥1. The exact affine lift is

    T^i(n) = p_i ( n + Σ_{j<i, step j odd} 1/(3 p_j) ).

Hence X_T≤2^(D*_T)(n+T/3). Divide the first bound by the latter factor and take logarithms. No distribution assumption on the successive parity windows is used.

## A two-sided odd-frequency bound without a no-crossing assumption

The same excess count has a second consequence, without assuming B_i≥αi. For a nonrepeating first T vertices of height at most X, take k=ceil(log₂ X)≥1. The overlapping-window sum differs from k B_T by at most k(k−1)/2, since |B_(T+j)−B_j−B_T|≤j. For any fixed 1/2<θ<1 the geometric binomial tail as above gives

    B_T/T ≤ θ − 1/k + (k−1)/(2T) + C_θ X^H₂(θ)/(T k^(3/2)).

Apply the same count to the complementary bits to obtain the matching lower bound with θ replaced by 1−θ and the error terms reversed. In particular if X_T≤T^(a+o(1)) along any sequence of nonrepeating segments, with fixed a≥1, every limiting odd frequency along that sequence lies in [1−θ_a,θ_a], where θ_a∈[1/2,1) is the unique upper-half solution of H₂(θ_a)=1/a. For a=1 the frequency must tend to 1/2. This bounds both frequency tails under a height budget, rather than only ruling out a nonnegative strip.

The seminar's later [weighted ballot and thin-orbit result](https://github.com/eliottcassidy2000/math/blob/7b38a14cd16502c890e604edbd7fc6f373cb99cd/research/collatz-thin-orbit-logarithmic-ballot-improvement.md) gives a stronger log-log correction for coefficient survivors. The proof here gets the same leading constant without bootstrapping a general thin-orbit estimate, and the two-sided frequency statement uses no ballot or no-crossing assumption.
