# A joint divisor-bank bound for the five-site carry edge

The [largest-prime](https://github.com/eliottcassidy2000/math/blob/ff2ebed82712e4e96d78a7dc98cb8486b9a6e3dd/research/euler-pascal-five-site-largest-prime-gap.md) and [largest-prime-power](https://github.com/eliottcassidy2000/math/blob/13f1fc926239c67fdd8991c1fd60a0a886a2f53c/research/shannon-pascal-five-site-largest-prime-power-gap.md) pointwise tests can miss a base whose **several** moderately large primes cannot split evenly. Retaining both marked odd slots gives a joint constraint.

Write h=(q−1)/2, M=1+|4h/3−s|. For an integer n define

    U(n) = min_(uv=n, gcd(u,v)=1) max(u,v).

The two factors keep whole prime powers. For every central-2 five-site tie sufficiently near the edge, there are absolute constants C,C' such that

    Q = q/gcd(q,RTW)   satisfies  U(Q) ≤ C M sqrt(q),
    q_rough = product of p^r exactly dividing q with p>C'M
                         satisfies  U(q_rough) ≤ C M sqrt(q).

Here the exact named offsets are R=q−2d, T=6b−q, H=3T−R and W=18(a+e)−12q=H−8R−36 in the usual orientation. The claims hold uniformly when M=o(sqrt q) (or for M≤c sqrt q with c sufficiently small and q large). They affect all quantized central branches.

**Example.** If q=p₁p₂p₃ with three distinct odd primes p_i ≍q^(1/3), then every non-reflected shortest five-site tie has Δ+O(1)≳q^(1/6). Each largest individual prime is below sqrt(q), so the isolated largest-prime or largest-prime-power tests alone give no power here. More generally for fixed odd n≥3 distinct comparable prime factors, the joint bound gives q^(1/(2n)). The endpoint cases already obey the [pointwise square-root gap](https://github.com/eliottcassidy2000/math/blob/f49bd79e1bb7867a5b9e846a9800fe1b0f2f4c4e/research/pascal-five-site-endpoints-square-root-gap-all-bases.md).

## Proof: assign full residual primary slots first

Let g_a=gcd(a,q), g_e=gcd(e,q) for the two large odd digits. The [real quadratic estimates](https://github.com/eliottcassidy2000/math/blob/dfcbbb0d1091fac038feb1af7ce07d13be023f3a/research/pascal-five-site-prime-power-edge-multiscale-gap.md) give an integral quadratic of value O(M²/q) at either x=2a/q or y=2e/q, after applying the corresponding reflection polynomial to the second slot. Neither quadratic can vanish exactly: the irrational profiles have no rational root, and for H=28 the roots allowed by the near-edge coordinates are 1/3 at x and 1 at y, impossible as 2j over an odd denominator. The reduced denominator of 2a/q is q/g_a and likewise for e. Therefore

    g_a, g_e ≤ C M sqrt(q).

For p^r exactly dividing q, each of the three differences R,T,W controls the truncated p-adic valuation of d,b,a+e, respectively. For example v_p(R)≥min(r,v_p(d)), since R=q−2d; the integer coefficients 6 and 18 in the other definitions can only raise the lower bounds. Since trace zero gives q|abde,

    r ≤ v_p(R)+v_p(T)+v_p(W)
          + max(v_p(g_a),v_p(g_e)).

To justify the inequality with no assumption that q is squarefree, first truncate the valuations of a,b,d,e at r, which preserves the lower bound r on their sum. The smaller truncated valuation of a,e is at most v_p(a+e) truncated at r. This yields the displayed inequality, including p=3. It follows that the full p-primary part of Q divides whichever of a or e has the larger valuation. Assign this *unsplit* primary part to that slot. Multiplying across primes gives a unitary factorization Q=Q_a Q_e with Q_a|g_a and Q_e|g_e. For a prime p>C'M none of the three nonzero offsets (all O(M)) is divisible by p, so the same assignment retains the whole p-primary part of q. This proves both inequalities.

For comparable primes with fixed odd n, argue under M=o(q^(1/(2n))); every prime then exceeds C'M, so q_rough=q. Any unitary split has a side with at least (n+1)/2 factors, of size ≳_n q^((n+1)/(2n)). The joint bound contradicts M=o(q^(1/(2n)). The comparison is analogous to the [atlas's grouped Smith-slot allocation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): assigning each local factor somewhere is weaker than fitting all assignments into two named capacities. It does not give an all-smooth power bound or a statement about prime gaps.
