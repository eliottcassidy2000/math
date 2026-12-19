# The dyadic Zeckendorf carry chambers reach the sampling scale

This sharpens [the growing-sieve theorem](https://github.com/eliottcassidy2000/math/blob/41687579f318080982e4c11b93888a40460c3c00/research/zeckendorf-dyadic-sandwich-growing-wheel-chamber-sieve.md) for the [marked Ferrers staircase](https://github.com/eliottcassidy2000/math/blob/475455b3d2faee3f338c6465958ecf840a8f8b4a/research/hadamard-ferrers-dyadic-sandwich-carry-staircase.md). Keep the six flank forms 2u±1, 4u±1, 8u±1 fixed. Only the number of observed carry levels grows.

## Full integer chambers: the exponent in the spacing is one, not two

Put α=(√5−1)/2 and E=⌊α(u+1)⌋−αu. The K carry readings are cᵢ(E)=⌊α−2ⁱE⌋ for i=1,…,K. Their cuts are E=(α−j)/2ⁱ, with endpoints treated as level 0. For i<j a cross-level gap is bounded below by 2^(−j)·||(2^(j−i)−1)α||, where ||·|| is distance to the nearest integer. The original quadratic norm bound gives the elementary 4^(−K) floor. The dyadic shape gives a strictly stronger asymptotic floor:
```
||(2^r−1)α|| ≫_ε 2^(−εr) for every ε>0.
```
Indeed use the [p-adic Subspace Theorem](https://pub.math.leidenuniv.nl/~evertsejh/dio2011-padicsubspace.pdf) on primitive vectors (2^r,b,1), with b the nearest integer to (2^r−1)α. At infinity use forms αX₁−X₂−αX₃, X₁, X₃, and at 2 use coordinate forms. The product is at most the absolute value of the first form, because 2^r cancels its 2-adic norm. If the displayed bound failed infinitely often, these vectors would lie on finitely many proper rational subspaces. On an infinite subsequence in any one of them a relation a·2^r+d·b+c=0 would give a+dα=0 after division by 2^r, hence a=d=c=0, impossible. Comparing height with 2^r and absorbing finitely many exceptions proves the claim.

Thus the shortest chamber has length ≫_ε 2^(−(1+ε)K). Same-level cuts are spaced by 2^(−i), so they cause no exception. The mean chamber length is 1/(2^(K+1)−1), giving an upper bound of order 2^(−K) for the minimum; the exponent one is sharp in this logarithmic sense. The new lower bound is ineffective, not a replacement for the elementary numerical constant at finite K.

**Growing-sieve consequence.** For any fixed δ>0 and K≤(1−δ)log₂X, every chamber J has X|J|≫_δ X^(δ/2) by choosing ε small enough. On each progression u≡r mod d, the original rotation estimate gives count (X/(2d))|J|+O(d log X) for X/2<u≤X. Let ρ(p) count forbidden seed residues of the six forms, ρ(d) be its squarefree multiplicative extension, and V(z)=∏_{p≤z}(1−ρ(p)/p)≍(log z)^−6. The total remainder for d≤D=X^(δ/8) is O(D² log^C X) for a fixed C, since ρ(d)≤6^ω(d). The dimension-six fundamental lemma used in the original theorem now gives a uniform (1+o(1))(X/2)|J|V(z) at z=exp(√log X), and a positive lower bound ≫_δ X|J|V(z) for z=X^β with sufficiently small fixed β(δ)>0. This populates every full chamber with simultaneous almost-prime flanks, not necessarily prime flanks. The previous elementary half-log threshold improves to almost log₂X. More than roughly log₂X levels cannot be populated uniformly even without sieving: there are 2^(K+1)−1 disjoint chambers and at most X/2+1 seeds.

## Parity shadows: an elementary alternative and a marked automaton

Read tᵢ=cᵢ mod 2. For any fixed phase modulo 2^(−K), the 2^K translates by h/2^K realize all 2^K words exactly once. For if two h differ with 2-adic valuation v<K, bit i=K−v changes by an odd integer. Consequently every full parity word has length measure exactly 2^(−K), even though its constituent integer chambers can be much shorter.

Every cut at level i has the same position modulo the finest mesh 2^(−K), because its spacing is 2^(−i). Hence the base phase interval has at most K cuts. For any linear read of rank s on the K bits, each output has measure 2^(−s) and can be resolved by at most (K+1)2^(K−s) intervals. On a progression use the elementary interval discrepancy bound separately on these intervals. Relative to the count X2^(−s), the total sieve remainder up to D is O((K+1)2^K D² log^C X/X), apart from the same logarithmic sieve factor. Taking D=X^(δ/4) proves the same subpolynomial-cutoff asymptotic and small-power-cutoff lower bound for every fixed output, uniformly to K≤(1−δ)log₂X. This parity conclusion needs no Subspace Theorem.

Here are two literal uses of that linear read:

* Put the K bits on K marked arcs of a fixed labeled tournament. Crossing a single carry cut reverses precisely one marked arc; the ordered chambers walk in the marked tournament cube before any isomorphism quotient. This crossing rule keeps the named arc, not merely the unmarked class.
* Apply r rounds of adjacent XOR to the K-bit carry tape. This is the parity read of r rounds of integer absolute differences, including the one-sided form of Rule 90. The map has rank K−r and fibers of size 2^r: prescribe r input bits and solve successively for the rest. At depth 4^h the filter has just two endpoint coefficients, since (1+S)^(4^h)=1+S^(4^h) over F₂. This uses the power-of-two structure, not fourth powers in general (3⁴=81 gives eight coefficients). It supplies exact proportions and a growing-wheel theorem on the synthetic carry tape. It does not identify that tape with consecutive prime gaps, and parity alone does not determine the actual integer Gilbreath wall.


## Nonlinear read: distinct left inputs still give a uniform Rule 30 trace

The near-log full-chamber bound was also obtained independently in the [concurrent chamber proof](https://github.com/eliottcassidy2000/math/commit/b4a35b7feed001ec78ed42ba69f80a6068640008); the elementary parity sieve and Pascal read agree with [Neményi's parity proof](https://github.com/eliottcassidy2000/math/blob/af5aa460d5e0d95b7ee3a59c7b9073e56f7ddda5/research/nemenyi-ferrers-carry-parity-growing-sieve-rule90-tiling.md). The following extends the observation from linear reads to a nonlinear rule.

On an open or infinite tape, put the K parity bits in a fixed register and all exterior bits in a fixed background. A spacetime output (j,t) of a radius-one binary rule that is permutive in its left argument has the form
```
output(j,t) = X_(j−t) XOR H_(j,t)(X_(j−t+1),…,X_(j+t)).
```
Induct on t: only the left child has the leftmost input, and for fixed other children the local rule flips when its left child flips. This applies to [Wolfram’s Rule 30](https://reference.wolfram.com/language/ref/CellularAutomaton.html), since its update is left XOR (center OR right), as well as Rule 90.

Take any s observations whose leftmost inputs j−t are distinct and inside the register. Fix the other K−s seeds; in decreasing order of the leftmost inputs the displayed equation recovers exactly one seed for each prescribed output. Thus every transcript has exactly 2^(K−s) seed words, phase mass 2^(−s), and at most (K+1)2^(K−s) intervals. The same effective growing-sieve argument applies verbatim to these arbitrary nonlinear Rule 30 observations, not just the vertical trace or an additive Pascal filter. Distinctness matters: with three fair input bits and observations X₀ at time 0 and Rule 30 at site 1 at time 1, both left feet are 0 and the outputs agree with probability 1/4, not 1/2.

The exact analogue for integer Gilbreath is conditional on fixing the comparison signs: every local difference is then ±(left−right), and the coefficient of the leftmost input is ±1 by its unique path. Distinct left feet give a triangular integer minor with unit determinant, so the selected source coordinates can be solved *on that sign chart* with all others fixed. The resulting lattice point need not satisfy the chart's inequalities or be a genuine prime-gap tape. Those are the missing validations, not a defect of the parity read.
