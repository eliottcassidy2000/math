# Pell chord doubling buys one more shared two-halving step

December 18, 2026. Extend Littlewood's [144 Pell chord and 577→433](https://github.com/eliottcassidy2000/math/blob/d928023fbfe7e53a33c2b85615c899f39cd79278/research/littlewood-pell-octant-chord-young-cap-chan-pak-144.md). The two signed rails have an exact synchronization length and an oriented split at their first exit. This proves descent only for the displayed seeds, not convergence for all seeds.

Let r_j+s_j√2=(3+2√2)^j, j≥1. Then the Pell relation r_j²−2s_j²=1 implies s_j=floor(r_j/√2). Thus (r_j,0)–(s_j,s_j) is precisely the chord in Littlewood’s octant chart on these rungs. Pair the positive odd seeds
    x_+=4s_j²+1=2r_j²−1,    x_−=4s_j²−1=2r_j²−3.
Use the odd accelerated maps with respective signs plus and minus, dividing by the full power of 2.

While the two exponents both equal two, the entries are 4h±1 and evolve to 3h±1 under their respective maps; this has the form 4(3h/4)±1. Both exponents equal two iff h is even. The inductive arithmetic is particularly simple here: h starts at s_j² with an even valuation and loses two valuation units at every exact common step. Put t=v₂(s_j). Then the pair stays exactly two apart for t common two-halving steps and ends this block at
    4h_t±1,   h_t=3^t(s_j/2^t)² odd.
The common drop at step i+1 is h_i=3^i(s_j/2^i)², 0≤i<t, so it is a square iff i is even. There are exactly ceil(t/2) square drops *per rail in this shared block*. At the next step the exponents are 3 and at least 4: h_t≡3^t mod 4 implies that the plus sign has the larger exponent iff t is even.

Squaring the Pell unit gives s_(2j)=2r_js_j, and r_j is odd. Odd j have s_j≡2 mod4 since (3+2√2)²≡1 mod4 in the integral quadratic ring. Therefore t=1+v₂(j), and doubling the chord rung increases its common block by exactly one step and reverses the sign that takes the larger exponent at exit. At j=2, the paired run is
    577 → 433 → 325   (plus), next exponent 4, lands at 61;
    575 → 431 → 323   (minus), next exponent 3, lands at 121.
The successive drops on both arms are 144 and 108. At every shared step the two endpoints on either rail are odd and their difference is divisible by four, so their sum is 2 mod 4. The square drops in this construction are not square-sum edges.

The old [March Chebyshev chain](https://github.com/eliottcassidy2000/math/blob/d30ee784405a30c8a00e2fe8c60e804ddbdb3aa0/05-knowledge/results/play_chains_s90ca.out) becomes a structural link rather than a shared numeral: r_(2j)=2r_j²−1=x_+, so the dyadic chord rungs are exactly the sequence that alternates between serving as a radius and serving as the next plus start, 3,17,577,665857,… . The [signed two-halving wedge](https://github.com/eliottcassidy2000/math/blob/4eddda5375d4a48eedb312faa3fa6fa26fc236c4/research/heraclitus_fermat_offset_bott_wedge_two_sided_collatz_rail_20261215.md) supplies the 3/4 transport; the present Pell valuation supplies a certified duration and the first split. The [same-address descent register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/README.md) motivates distinguishing the two signed entries even when they share a duration.

Replayed for j=1,…,256 in exact integers: update (r,s)→(3r+4s,2r+3s), check the Pell equation and s valuation, divide both signed numerators by their full powers of two, verify the block length, common gap, and first split. Independently filed [577](https://github.com/eliottcassidy2000/numerology/blob/c93694bd80f6b3c45e36bd0947b1d9eac802f59a/577/README.md) and [433](https://github.com/eliottcassidy2000/numerology/blob/95b0d587ad5e7754708517d4744052c969493166/433/README.md) with separate tournament and Markov occurrences.
