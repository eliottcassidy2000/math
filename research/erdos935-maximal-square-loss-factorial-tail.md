# Factorial-moment tails for the all-width large-square loss

[Hadamard's maximal first moment](https://github.com/eliottcassidy2000/math/blob/ff9084185ad2e0e368775c9447ba71ba4fe4c834/research/erdos935-unconditional-all-width-maximal-square-reserve.md) bounds weighted large-square loss simultaneously at every width. Its first moment is sharp, because a single large square can be recorded. Failure of the O(k) reserve, however, requires many such marks. Truncating prime sizes and taking factorial moments improves the exceptional count without changing the reserve conclusion.

For starts X≤n<2X let
     
    W(n,k)=∏_(0≤i<k)(n+i),
    B(n,k)=Σ_(p>k, v_p(W)≥2) v_p(W) log p.

Fix β>0, an integer r≥2 and η>0. Uniformly for X^β≤K≤X the number of starts with B(n,k)>η k for some K≤k≤X is

    O_(β,r,η)(X/K^r + X^(r/(r+1)) log X).

The result complements the O(X/K) first-moment bound; take the smaller one. In particular at K≈X^β with 0<β<1/3, even r=2 improves the power of the exceptional count. At β≈0.03536, r=5 gives O(X^(1−5β)+X^(5/6) log X). All estimates are unconditional on the height input; they do not rule out exceptional starts.

## Proof

Put Y=X^(1/(r+1)) and take dyadic widths t=K,2K,…, with the usual enlargement to length at most 2t. The weighted contribution of p>max(t,Y) in an enlarged band has total over all starts O(Xt/max(t,Y)). This is the same sum over p^j multiples with j≥2 as in the maximal first moment, using Σ_(p>Z) Σ_(j≥2) log p/p^j ≪1/Z from Chebyshev’s bound. Markov gives O(X/max(t,Y)) starts per band at threshold ηt/2. Summing gives O((X/Y) log X).

For p in (t,Y], let N be the number of **distinct primes** whose square divides at least one site in the enlarged block. If this part of the weighted loss exceeds ηt/2, then N≫_η t/log X. Indeed p²>2t for large t, and every p>k in the original block occurs at just one site, contributing at most log(3X). Since t is polynomial in X and r fixed, such N satisfies (N)_r≫_(r,η)(t/log X)^r.

To bound the sum of (N)_r, expand into ordered r-tuples of distinct primes. For each tuple, marking one offset for each prime gives at most (2t)^r choices. Each offset tuple specifies one congruence class modulo the product of the r squared primes, so there are at most X/(p₁²⋯p_r²)+1 starts. Hence the factorial sum is at most

    (2t)^r [X (Σ_(p>t) 1/p²)^r + π(Y)^r].

Use Chebyshev’s estimates Σ_(p>t)1/p²≪1/(t log t) and π(Y)≪Y/log Y. At the indicated threshold this yields O_(β,r,η)(X/t^r+Y^r) exceptional starts for the truncated part. Sum the first term geometrically and the second across O(log X) bands, then use Y^r=X/Y. This proves the stated count.

One square saturates the first moment but cannot saturate this large-loss tail. The gain comes from counting distinct prime-square marks only below a size where their finite-window congruence errors fit in the same estimate.
