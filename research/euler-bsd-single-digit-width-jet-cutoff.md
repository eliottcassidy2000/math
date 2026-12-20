# The ordinary jet cutoff at every single-digit base-q width

The [prime-power width law](https://github.com/eliottcassidy2000/math/blob/5e923271742cf1da0af051c6e697c6c7c71594a7/research/bsd-ordinary-power-boundary-jet-cutoff.md) extends to all L=m q^a with 1≤m<q. For a prime q, precision D≥1 and L+1 jets, a saving s∈[1,L] off D+L is possible exactly when

    [D,D+L−s] contains a multiple of q^(a+s).

Put K=D+L−s. If K<L, its leading monomial survives and the interval lies strictly below the first positive multiple. Otherwise at jet j the required binomial valuation is j−(L−s). For the top coefficient j=L, the last L factors contain exactly L/q^h multiples of q^h for all h≤a: these cancel the corresponding factorial terms. Since L<q^(a+1), the window contains at most one multiple M of q^(a+1), and all higher gains come from that M. The top coefficient thus requires v_q(M)≥a+s. If M<D, put r=K−M>L−s. The last r factors are M+i for 1≤i≤r<L<q^(a+1), so their valuations equal those of i. The coefficient at j=r has valuation zero and fails. Conversely if M≥D, all demanded windows contain it. Each shorter window already pays the factorial floor at h≤a; it has no factorial cost at higher h, and M supplies s further digits. This proves both directions.

For uniformly sampled precision phases modulo q^(a+L), the probability of saving at least s is (L−s+1)/q^(a+s) for 1≤s≤L. The limiting comparison law for fixed q,m has tail m/q^s for s≥1 and mass 1−m/q at zero. Its total variation distance to the finite law is exactly q^(−a−2): the tail deficit is (s−1)/q^(a+s) up through s=L+1, and m/q^s thereafter. This increases to s=2, then decreases (allowing a tie); telescoping the one sign change gives its maximum, q^(−a−2).

The proof isolates the reusable threshold: the top falling factorial pays all the lower valuation levels exactly, and the whole window holds at most one higher-order multiple. The endpoint coefficient must still be checked. This is the same split between a bulk valuation read and a named carry in the linked Ferrers/Pascal work, but it is not a mixed-family transfer for the BSD manuscript or a claim about prime frequencies.

Independent replay (51,037 comparisons): q=2,3,5,7,11; q^a≤64, m<q, L≤160, s≤L with q^(a+s)≤10^12; test D=1,…,45 and positive D from q^(a+s)−L through q^(a+s)+4. For each j increase the binomial valuation by v_q(K−j+1)−v_q(j), compare every required valuation through min(K,L), and match against the stated interval.
