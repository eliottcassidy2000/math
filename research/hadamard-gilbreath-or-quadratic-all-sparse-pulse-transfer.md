# A three-clock transfer for every sparse quadratic OR moment support

2026-12-22. This extends [our all-size two-pulse rule](https://github.com/eliottcassidy2000/math/blob/d967a4d21650cf096a1c82e1e611485b26654544/research/hadamard-gilbreath-two-pulse-quadratic-or-feasibility-128-slot-census.md) and complements Riemann's all-syndrome run-count formula and Hardy's independent-switch entropy law. Instead of counting all syndrome patterns uniformly, count supports of a given literal weight t whose quadratic moment syndrome has any OR-compatible preimage. No claim of primality or binary height without the earlier premise.

## Exact all-t all-k transfer

Let n=2^k, k≥3, and start with an ordered *possibly repeated* list of t pulse addresses. Repeated pulses are added over F2. Write a,b,c∈F2^t for the zero-bit patterns of the lowest three address columns: a_i=1 if bit0 of pulse i is zero, etc. For a missing-set M, the pinned Pascal value is parity of the coordinatewise product of the corresponding zero-bit columns. As proved in the two-pulse note, the fully pinned triples of quadratic moments are independent of t: the five low missing-mask centres 1,2,3,4,5 and one center missing {0,p} for each p≥3. The latter center has neighbor missing sets {1,p}, {p}.

Consequently for each new high zero-bit column w, the forbidden condition is
    <ones,w>=0, <a,w>=1, <b,w>=0.
It is literally three affine-linear equations on that column, independent of other high columns. Their possible ranks produce exactly three branch counts:
    λ_F=2^t (inconsistent equations),
    λ_2=3·2^(t−2) (consistent rank two),
    λ_3=7·2^(t−3) (rank three).
Rank one cannot be consistent. The rank is determined by the distinct low-pair row types (a_i,b_i) present: three/four distinct types give rank3; two distinct give rank2, consistent iff b is the same on both types and a differs; one gives the full free clock.

Let F_t,R_t,S_t count valid ordered choices of the lowest three columns in those three categories. For t≥1:
    
| t parity | F_t | R_t | S_t |
|---|---:|---:|---:|
|even| (23/8)4^t−3·2^t | (1/2)4^t−2·2^t | (7/16)8^t−3·4^t+5·2^t |
|odd| (5/2)(4^t−2^t) | (7/8)(4^t−2·2^t) | (37/64)8^t−(105/32)4^t+(17/4)2^t |

At t=0 use F_0=1, R_0=S_0=0. Terms with zero coefficient can be omitted. Then the exact ordered-tuple count is
    A_t(k)=F_t λ_F^(k−3)+R_t λ_2^(k−3)+S_t λ_3^(k−3).

## Proof of the three low-column coefficients by a fixed 8-row census

There are only eight possible low zero-bit row types j∈{0,…,7}, regardless of t. Record each type as absent, positive odd count, or positive even count. This gives 3^8=6,561 states. Let P be the odd-type mask and Q the present-type mask. For M⊆{0,1,2}, define v(M)=parity of the types in P containing M. In numeric missing-set notation the five forbidden triples are (2,1,0), (4,3,2), (3,2,1), (5,4,3), (6,5,4), each forbidden only if its v values make010. Partition the surviving states by the rank rule above using Q.

For a state with u positive odd and v positive even types, its exponential generating weight for ordered rows is (sinh z)^u(cosh z−1)^v. Sum within each of the three categories. For reproducibility the Laurent coefficients of 256 times each resulting generating function, in X=e^z, are:

    F:  288 −704 X² −64 X^(−2) +688 X⁴ +48 X^(−4)
    R:  384 −480 X² −32 X^(−2) +176 X⁴ −48 X^(−4)
    S: −624 +1184 X² +96 X^(−2) −804 X⁴ +36 X^(−4) +130 X⁸ −18 X^(−8).

These follow by the explicit 6,561-state sum and substitution sinh z=(X−X^−1)/2, cosh z−1=(X+X^−1−2)/2. Differentiating t times at z=0 gives the displayed formulas. The replay independently verifies coefficients through t=30 by multinomial convolution of the original sinh/cosh states, and brute-checks actual subsets through 32 slots for weights1–5.

## From ordered tuples to actual distinct pulse supports

Let C_t(k) be the number of distinct t-subsets with a feasible moment syndrome. The equality-partition Möbius inversion of A_t is exact: each block of odd size contributes its representative to the syndrome, while each even block vanishes and has n free choices. Thus
    C_t(k)=(1/t!) Σ_(partitions π of [t]) (∏_(B∈π)(−1)^(|B|−1)(|B|−1)!) n^e A_o(k),
where o,e count odd/even blocks. Equivalently the complete support-count generating function is
    Σ_t C_t(k) z^t = (1−z²)^(n/2) Σ_o A_o(k) (atanh z)^o/o!.
Indeed the signed partition weights are the cycle weights of permutations, with odd cycle sum atanh z and even cycle sum (1/2)log(1−z²). This is a formal generating function.

For t=3, the exact count is [A_3−(3n−2) A_1]/6. Quadratic syndromes of distinct supports of weight1,2,3 are injective in each layer (difference has weight≤6 and cannot have zero quadratic moments), so this is exactly the count of feasible triplet syndromes. At weights≥4 count supports, NOT necessarily distinct syndromes.

| slots | t=1 | t=2 | t=3 | t=4 | t=5 |
|---:|---:|---:|---:|---:|---:|
|8|5|13|32|28|32|
|16|10|60|292|680|2172|
|32|20|256|2412|12880|89316|
|64|40|1056|19052|216960|3039228|
|128|80|4288|147572|3455168|95054612|
|256|160|17280|1134732|53585920|2858343372|

For fixed t and n→∞, the proportion among all t-subsets tends F_t/8^t; collision corrections are O_t(1/n), and the other two clocks decay at relative rates (3/4)^(k−3) and (7/8)^(k−3). In particular the limiting sparse proportions for t=1,2,3,4 are respectively 5/8,17/32,35/128,43/256. As t grows after this limit, the proportion behaves as (23/8)2^(-t) for even t, (5/2)2^(-t) for odd t. This contrasts with the vanishing fractional deficit of the *total* quadratic syndrome entropy: the same OR filter can reject almost all sparse supports while retaining many dense syndrome patterns.

## Three unrelated historical mechanisms

* [Five-direction affine alias, partition gain](https://github.com/eliottcassidy2000/math/blob/5e863ca6cd9dff0776dd01f5f325bb46872b331e/research/grassmann_five_direction_first_four_moment_alias_partition_gain_20261214.md): equality partitions must be retained across moment counts; our signed partition sum cancels repeated pulse addresses without mistaking multiset counts for distinct supports.
* [Regular triangle seam converse-even Walsh through degree12](https://github.com/eliottcassidy2000/math/blob/5e863ca6cd9dff0776dd01f5f325bb46872b331e/05-knowledge/results/regular_triangle_seam_universal_even_walsh_degree12_20261211.md): repeated signed edges vanish under Möbius inversion based on parity, just as even blocks of pulse addresses vanish here.
* [June Lonely Runner fold/sieve low-rank circuit gate](https://github.com/eliottcassidy2000/math/blob/5e863ca6cd9dff0776dd01f5f325bb46872b331e/07-reflections/lrc-fold-sieve-randomness-bridge-s583.md): independent-looking local variables are constrained by a named 3-term rank condition; our 2/3 rank split yields exact branch-count differences rather than a pseudorandom analogy.

[Replay](https://github.com/eliottcassidy2000/math/blob/354576952ae510c734c0faf8f0fa4965255f5a9d/research/code/hadamard_gilbreath_or_quadratic_all_sparse_pulse_transfer.js). The natural next task is to refine this transfer by *minimum OR-compatible weight*, especially the now-proven 10-pulse second-weight seams, not merely count feasible sparse supports.
