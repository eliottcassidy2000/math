# Quadratic Segre slopes sharpen the five-tetrahedron radius

This extends the [cubic-slope prime-center construction](https://github.com/eliottcassidy2000/math/commit/6507a23a47a709df6b4fb55dfb008ad29b47d88b) without changing its arithmetic progression or its fixed-sum and reflected-pair exclusions. The new direction has quadratic, not cubic, growth in the slope parameter, with constant fifth coordinate.

For integer a≥2 put U=2a²−1 and define a line of five offsets

    r(t) = b + t v,
    b = (1−4a, 3−4a, 4a−3, 4a−1, −1),
    v = (U+a, U−a, −U, −U−1, 1).

On the whole line Σr_i=Σr_i³=−1. To see this, use the triples x=(r_1,r_2,r_5) and y=(−r_3,−r_4,−1). They have equal sums. Pair the first, second, third pair-sums of x with the first, third, second pair-sums of y respectively (pair-sum i omits coordinate i). The ratios are (2a−1)/(2a), a/(2a−1), and 2. Both the constant and linear coefficients obey these ratios, and their product is one. The equal-sum identity for the sum of three cubes now gives equality of the two cube sums. All five slope coordinates are nonzero.

## Quantitative prime-center escape

Put Q_a(t)=(Σr_i²−1)/2, L₀=32·121·3·7·19·23·47, L=7L₀, and T(x)=(x³−x)/6. Impose a≡t≡2 mod L. The first line at a=t=2 has offsets (11,5,−9,−9,1) and Q=154. Therefore Q≡154 mod L, and v₇(Q)=1. Use odd prime centers m≡89 mod 2L and put d=Q_a(t)−(m−1)/2. The target is exactly ΣT(m+r_i)=5T(m)+md and d≡110 mod L₀, with the same locally soluble but mostly globally missed fixed-sum class as in the [short-shell theorem](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/cauchy_pollock_five_fixed_sum_clebsch_shell_20261211.md).

On a large center scale Y choose one a≡2 mod L with a∼κ Y^(1/12), where κ is a sufficiently small constant. For each prime center in a fixed-proportion interior interval choose the first positive t≡2 mod L with Q>(m−1)/2. The threshold is in the increasing range, with t≍√Y/a²≍Y^(1/3). The moving quadratic crosses with 0<d=O_L(a²√Y), so κ makes d+1<Y^(2/3). There are O_L(Y^(1/3)) possible t-blocks. Within each block m↦d is injective; the prior fixed-sum theorem and v₁₁(d)=1 allow only O_ε(Y^(4/9+ε)) fixed-sum successes. Hence O_ε(Y^(7/9+ε)) centers are discarded, leaving ≫Y/log Y primes by the prime number theorem for the established fixed progression. The shared-reflected-pair exclusion from the prior construction is unchanged: it uses only v₇(Q)=1, Q≡0 mod 7, the prime center, and the short shell. Different surviving prime centers give different targets, because the shifts O(Y^(5/3)) are smaller than the order-Y² shell spacing.

Here ||v||₂²=4U²+3U+3, ||v||∞=U+a, and ||b||∞=O(a). Thus the reset ratio is 1/2+O(1/a), and

    ||r||∞ ≤ ||r||₂/2 + O(√Y/a+a)
             = √m/2 + O(√Y/a+a+a²)
             = √m/2 + O(m^(5/12)).

The negative pair has separation |t−2|, all other distinctness follows from the growing slope gaps or opposing signs, and all indices are positive for large m. The prior exact five-slot bound still gives R_min≥√m/2 on these targets. Consequently every sufficiently large [X,2X] contains ≫X^(1/3)/log X exact targets with minimum radius √m/2+O(m^(5/12)), with no index-sum-5m witness and no shared reflected-pair witness inside any fixed C√m for C<1/√2. This improves the error exponent 4/9 to 5/12, not unrestricted Pollock coverage.

## Sharp directional order for integral all-nonzero slopes

Let a five-component integer vector w have all coordinates nonzero, Σw=Σw³=0, and R=||w||∞. Then ||w||∞/||w||₂−1/2 is at least a universal positive constant times R^(−1/2). The displayed directions attain this order.

To prove this, the largest squared norm in the real sum-zero cube of radius R is 4R², attained only by permutations of (R,R,0,−R,−R). This follows by convexity at the slice's extreme points (all but one coordinate is an endpoint), and strict convexity rules out any nonextreme maximizer. By compactness in the normalized cube, either the squared norm gap is at least cR² for a fixed c>0, or, after sorting, w=(R−a₁,R−a₂,e,−R+a₃,−R+a₄) with nonnegative a_i and D=Σa_i≤R/2. Here e=a₁+a₂−a₃−a₄ is a nonzero integer. Cubic cancellation gives 3R²|e|≤3R D²+2D³, so D is bounded below by a constant times √R. The squared norm gap is 2RD−Σa_i²−e²≥RD. Converting this gap to the ratio proves the lower order. In the explicit direction a≍√R and e=1, which explains the gain over cubic slope growth.

Replay: `03-artifacts/scripts/hadamard_pollock_quadratic_segre_slope_replay_20261211.js` checks 2,499 exact line identities and 25 large same-gate tetrahedral sums.
