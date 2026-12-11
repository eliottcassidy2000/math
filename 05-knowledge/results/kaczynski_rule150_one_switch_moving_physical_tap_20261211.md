# One move closes most of the Rule 150 physical-tap gap

2026-12-11. [Hadamard's fixed-site law](hadamard_additive_rules_physical_site_reset_classification_20261211.md) separates an arbitrary fixed parity mask from one stationary physical tap. A single physical tap permitted to **move once** can match the parity optimum at all widths except the pure resonance family. At the flagship width 191 one move lowers the guaranteed horizon from 189 to 127. A valuation-rank bound proves that even arbitrary adaptive motion cannot reach the 96-row parity optimum there (at least 99 are needed).

The strip has h=n-1 hidden cells and two raw boundary streams, as in [Riemann's reset theorem](riemann_additive_elementary_rules_exact_linear_probe_resets_20261211.md). The difference evolution for Rule 150 (or 105) is M=A(P_h)+I over F_2. The horizon recovers the final hidden state, not the initial one.

## A one-switch schedule

If 3 does not divide n, the endpoint tap takes h rows and is optimal. Otherwise write n=3 B m with B=2^s, m odd. For m>=3 take site i=3B for the first h-3B+1 rows and then move to site 1 for B-1 rows. This takes exactly

    h-2B rows, the optimum even among unrestricted one-bit masks.

For m=1 and B>=2 take site i=3B/2 for the first 3B/2 rows and then move to site 1 for B/2-1 rows. This takes

    2B-1 rows (127 when h=191).

The exceptional small h=2 works in two endpoint rows. Direct linear-rank replays tested both schedules with s<=6 and m=1,3,5.

**Proof.** If d=gcd(n,i)=3·2^v, the fixed-site kernel has characteristic polynomial

    F_d(X+1) = X^(2·2^v) (X+1)^(2^v-1)

by the Fibonacci doubling identity and F_3(Y)=Y²+1. Write a=2·2^v, b=2^v-1. The first h-a-b measurements at that site span its entire observable quotient. The unseen space is therefore a nilpotent block of length a and an invertible block of dimension b. In the displayed schedules h-a-b>=a+1 (or b=0 and the same inequality still holds), so by the time of the switch its nilpotent block is gone. The endpoint is cyclic on the remaining persistent block, so b consecutive endpoint rows resolve it. The total is h-a. For m>=3 the nilpotent dimension of the entire strip is 2B, making h-2B the dimension lower bound at any horizon; the parity optimum agrees. For m=1 take a=B and the displayed bound follows.

## Why a moving physical tap still cannot reach the parity floor at pure resonance

Suppose n=3B and h=3B-1. On the zero-observation branch of any successful schedule of T rows, let i_j be the site used at j=0,...,T-1. This includes adaptive schedules, since all these site choices are fixed along that branch. In the cyclic polynomial model with characteristic polynomial

    C=X^(2B)(X+1)^(B-1),

the available observation rows are X^j F_(i_j)(X+1). To recover the final state their span must contain the ideal (X^(T-1)) in F_2[X]/C. In the feasible range T<=2B, this ideal has dimension h-T+1. The rank of the observation rows reduced modulo X^(T-1) is consequently at most 2T-h-1.

A physical site polynomial has X-valuation in {0,2,4,...,B}, where the positive list consists of powers of two (not all even integers). For every early j<T-1-B the corresponding reduced row is therefore nonzero with valuation j plus one of these log_2 B+1 choices. A given valuation can occur at most log_2 B+1 times among different j, and rows of distinct valuation are linearly independent. Hence necessarily

    2T-h-1 >= ceil(max(0,T-1-B)/(1+log_2 B)).               (1)

For B>=4 this rules out the arbitrary-parity optimum T=3B/2, and shows an additional Omega(B/log B) rows along the pure resonance family. The equation gives lower bounds 7,13,25,50,99 at widths 11,23,47,95,191. The upper and lower match at width 11 (7 rows); the exact moving optimum at larger resonant widths remains open. For adaptive schedules the prescribed boundary streams can also be chosen zero: Riemann's independent exterior control realizes any hidden difference and keeps the same raw streams through the horizon, so the rank lower bound applies to actual finite-seed pairs.

Archive prompts: [Mazur and polynomial continuation map](https://github.com/eliottcassidy2000/math/blob/9c0a0c9a47c373b95e9d0118e6156193cbc09e5c/05-knowledge/results/research_continuation_map_20261208.md) suggested keeping the marked polynomial coordinate through a change of chart; [nilpotent Cartier descent](https://github.com/eliottcassidy2000/math/blob/9ad76974e58d6fa433558bb6be41fad2d8ec5a32/05-knowledge/results/curved_habiro_nilpotent_connection_cartier_descent_20261210.md) suggested separating the nilpotent block from the persistent return before gluing; [Dickman fractional packing](https://github.com/eliottcassidy2000/math/blob/12b56f7fa4b8bc45255163cf23dfdc8ccf7c44ff/05-knowledge/results/dickman_continuous_packing_fugacity_fractional_tail_20261210.md) suggested charging the surviving early valuations as a separate occupancy cost.
