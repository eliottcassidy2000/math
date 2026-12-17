# A Gaussian law for the typical two-panel Mondrian side exponent

The sharp extreme coefficients, [−2/5](https://github.com/eliottcassidy2000/math/blob/75d6192239fd0b543388ab148a458c1d7cfbdc74/research/mondrian-two-panel-sharp-two-fifths-logarithmic-dip.md) and [+1](https://github.com/eliottcassidy2000/math/blob/bb8da9363dc4bbb3de57411481581e44fd9c2fc5/research/mondrian-two-panel-sharp-positive-logarithmic-envelope.md), are rare addresses. For uniformly random N in the integer interval [2^k,2^(k+1)), let d_N be the minimum exponent of 2 in the side in the same two-24-panel full-cut grammar. Then

    (d_N − N/5 + k/5) / sqrt(k)   →   Normal(0, 3/125).

The result is for the **actual minimum** in the grammar, not just the consecutive-arm upper construction. It is a central limit law, not an exact lattice local limit.

## The typical optimum reduces to two linked digit counts

Put F=floor(N/2), q=floor(N/5), and v=v₂(N). All but O(k^−3) of the counts satisfy

    5d_N = N + 2v − s₂(F) − s₂(q) + O(log k).                 (1)

To prove this, take a fixed sufficiently large C, set h=ceil(4 log₂(k+2)), and restrict q to be more than C(k+1) from every multiple of 2^h. The excluded fraction is O(k/2^h)+O(k/2^k)=O(k^−3), since each q has five preimages except possibly at the boundaries. On this event any O(k) displacement from q changes its digit sum by at most h; also any O(k) displacement from floor(2N/5)=2q+bit changes its digit sum by at most h+1. Choose C to dominate the fixed constants in these displacements below.

For the lower bound, a minimizer has d_N≤N/5+O(k) by the established uniform construction. The exact [three-spine ledger](https://github.com/eliottcassidy2000/math/blob/75d6192239fd0b543388ab148a458c1d7cfbdc74/research/mondrian-two-panel-sharp-two-fifths-logarithmic-dip.md) then puts both arm sizes within O(k) of 2N/5: each inner budget is at most 2d_N−v+O(1), and the outer one is at most d_N. In the ledger x,y are within O(k) of q and z within O(k) of 2q. Thus s₂(x)+s₂(y)−s₂(z)=s₂(q)+O(log k). The joint inner budget is at most 4d_N−2v+O(1). The outer term E_o+s₂(u) is at most d_N+s₂(F)+O(1): for a negative outer swing use u=F; for a positive one use E_o≤d_N−v and u=floor((N−1)/2). At even N, s₂(F−1)=s₂(F)+v−2, so the upper endpoint absorbs that change. Summing in the exact ledger proves the lower half of (1).

For the upper bound, use the [actual one-late-prime construction](https://github.com/eliottcassidy2000/math/blob/97339aaabf67098f20921d6e4f81e692747d1a52/research/mondrian-two-panel-one-fifth-logarithmic-error-one-late-prime.md) with a the nearest even integer to

    [4F + 19 − 2s₂(F) + 3s₂(q) − v]/5.

This is 2N/5+O(k), so the same spacing and prime proof still applies. Its two exact denominator costs are 2F−2a−s₂(F)+s₂(a) and 3a−2F−19+s₂(F)−2s₂(a)+v. They differ by O(log k), since s₂(a)=s₂(q)+O(log k) on the good event. Their (3,2)-weighted average is [2F−38−s₂(F)−s₂(a)+2v]/5, which gives the matching upper half of (1). No pointwise formula is asserted on the excluded carry boundaries: those include the unusual extremizers.

## The shared binary division clock gives variance 3/5, not 1/2

After its fixed leading 1, N has k independent fair bits e. Long division by 5 keeps a remainder r∈{0,1,2,3,4}, produces b=floor((2r+e)/5), and goes to r'=(2r+e) mod 5. The output sum is s₂(q); the input sum differs from s₂(F) by at most one. The chain is irreducible, aperiodic and has uniform stationary distribution; entries can be reached by ordinary binary words, state 0 has a self-loop, and each of the two maps r↦2r+e is a permutation.

For the centered increment g=e+b−1, use a state correction h(r) in order r=0,...,4:

    h = (−4/3, −1/3, 0, 1/3, 4/3).
    ξ = g + h(r') − h(r).

The two values of ξ per state are (−1,1), (−2/3,2/3), (1/3,−1/3), (−2/3,2/3), and (−1,1). Each row is centered. Their stationary mean square is (1+4/9+1/9+4/9+1)/5=3/5. The h terms telescope.

For a short self-contained limit argument, tilt each transition by exp(t ξ), obtaining the analytic 5-by-5 matrix P(t). The stochastic P(0) has simple eigenvalue 1 and a spectral gap. Row centering gives P'(0)1=0; differentiating the normalized right eigenvector and eigenvalue shows its first derivatives vanish. The second derivative of this eigenvalue is the stationary average of ξ², namely 3/5. With t replaced by t/sqrt(k), its k-th power tends to exp(3t²/10) and the other spectral modes vanish. This yields the Gaussian limit with variance 3/5 for the two digit sums divided by sqrt(k); the start state is immaterial. Lastly v/sqrt(k) tends to zero in probability by its geometric tail, and the error in (1) is o(sqrt(k)) on a density-one set. Division by 5 gives variance 3/125 for the side exponent.

The archive connections are the [common-mark refinement atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) clock-versus-cokernel distinction (A07, the period does not give the cost), the guarded carry address (C06, deleting low bits is legitimate only away from a boundary), and the prime-ending conservation read (B10, a joint transition matrix carries the covariance). Here the remainder-five transducer explains a genuine correlation: replacing the two digit counts by independent fair counts would predict the wrong variance.