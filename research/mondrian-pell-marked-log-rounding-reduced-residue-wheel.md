# Strip the forced Pell orders, then read a reduced-residue wheel

This answers the multiquadratic log-gap question posed in the [good-prime axis clocks](https://github.com/eliottcassidy2000/abstract-structures/blob/faa2c8493a3597ab28adb940d94dbf65bbb46631/concepts/guarded-computation/mondrian-pell-minimum-gap-all-good-prime-axis-clocks.md), for the pooled two minimum taller-than-wide gap-768 packets only. It is not an average across different actual signed gaps, or a claim about the full best-aspect envelope.

Mark a finite set S of good primes at positive exact root-depths r_p on their allowed axes. Use a_p for each odd order divisor, s_p for its initial valuation, and e_p=r_p−s_p. Let C=lcm(a_p) over the marks. If any e_p<v_p(C), the bank is empty. Otherwise let

    K = lcm(C, product_(p∈S) p^e_p),
    R = product_(p∈S) p.

On the two packets together the sites are the positive odd exponents m. By the source's valuation identity the exact retained exponents are **m=K t, with t odd and gcd(t,R)=1**. Thus all order interactions and requested depths are concentrated in K; after division by K, the only remaining information is the squarefree wheel R. In particular the normalized rounding law does not depend on depth unless compatibility fails. The log budget along these packets is 4m log α + constant + o(1), so set H=8K log α. In units H the pooled candidate clock is integral, with allowed lattice residues k being those with gcd(2k+1,R)=1. Since R is odd, a translation by the modular inverse of 2 turns this into the ordinary reduced-residue wheel modulo R.

## Explicit tail without enumerating a Pell orbit

For j≥0 put C_j equal to the number of cyclic length-j blocks of **forbidden** integer positions in this wheel, with C_0=R. In terms of the distinct residues occupied by J⊆{0,…,j−1} at each p, inclusion–exclusion gives

    C_j = sum_J (−1)^|J| product_(p|R) (p − |J mod p|).

A uniformly sampled log budget in the long-run limit sees backoff D=elapsed distance since the previous arrival. In units of H, its tail at integer j is C_j/R, and between integer knots it is linear. Indeed a gap of length g contributes (g−x)_+ to the tail at offset x, and it contains exactly (g−j)_+ integer starts of a forbidden block of length j. The density of sampling is uniform under log-uniform budgets; ordinary integer budget sampling is not asserted to be uniform in phase. Integrating the piecewise-linear tail gives

    E[D]/H = 1/2 + (sum_(j≥1) C_j)/R.

For two distinct odd primes p,q, C_1=p+q−1, C_2=2 and C_j=0 for j≥3: a pair of adjacent forbidden positions must use different primes, and a length-three block would reuse one prime across distance at most two. CRT gives exactly two choices for the first residue of an adjacent pair. Thus the counts of gaps 1,2,3 are respectively pq−2p−2q+4, p+q−5, 2, and the mean is **1/2+(p+q+1)/(pq)**.

## Same K, three different clocks

On the gap-768 horizontal axis, the order at 29 is 1, the order at 59 is 29, and both s_p=1. Consequently the following three comparisons all have exactly K=29 and hence the same weak spacing H:

| Exact marks | Squarefree wheel | Gaps in units of H | Mean in units of H |
|---|---:|---|---:|
| depth 2 at 29 only | 29 | 27 of 1, one of 2 | 31/58 |
| depth 1 at 59 only | 59 | 57 of 1, one of 2 | 61/118 |
| both | 1711 | 1539 of 1, 83 of 2, two of 3 | 1889/3422 |

So conditioning on the same order-derived spacing does not fix the backoff, but the additional reduced-residue wheel does, exactly. Exact depth one at 29 with a positive 59 mark is still impossible. All depths in this note refer to the square roots; the actual square multipliers have double valuations. The spacing law follows from the marked Pell exponents; it neither follows from, nor replaces, the additive CRT gap average for the Bézout frame.

An independent finite check of the three rows is to list k in range(R) with gcd(2k+1,R)=1 and count circular gaps between consecutive retained indices. No Pell power or real rounding occurs in that check.
