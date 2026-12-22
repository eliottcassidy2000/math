# Single-anchor lag rigidity for adjacent decimal digits, and a two-state carry graph for the 6/7 problem

This develops [Euler's lag-gap test](https://github.com/eliottcassidy2000/math/commit/b6cfa75a789ef9bd8fcff650f6b5d46451d3f0f7), the earlier [Hadwiger–Nelson decimal-tail controls](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/heraclitus_pi67_missing_digit_unit_distance_and_irrationality_control_20261212.md), and the [Schanuel-compatible controls](https://github.com/eliottcassidy2000/math/blob/main/research/heraclitus_pi67_schanuel_consequences_compatible_with_missing_digits_20261212.md). It states exact equivalences and a specific analytic test for the actual π orbit. The infinite 6/7 exclusion is not established.

The two linked manuscripts are Sayed Barez's [Mahler classification in the algebraic closure of the field of E-values](https://hexagonmath.org/2612.05855v1) and [The digits of e and finite automata](https://hexagonmath.org/2612.05926v1), both AI-generated preprints marked as not human-checked. The latter source uses Padé box estimates, then repeated blocks at positions linearly bounded in block length, and a separated-scale product theorem. Its claimed conclusion is superlinear subword complexity outside a logarithmic-density-zero set. Even granted, these mechanisms apply to their stated E-value hypotheses; π's membership in that field is not supplied, and superlinear complexity alone would not exclude two-symbol tails. Below we keep a stronger, exact obstruction rather than relying on that implication.

## 1. All pairwise lag tests reduce to a single anchor

Put C={Σ ε_i 10^(-i): ε_i∈{0,1}}, E=C−C={Σ δ_i10^(-i):δ_i∈{−1,0,1}}. Membership modulo 1 always means membership in this compact signed set mapped into R/Z.

**Theorem.** For an irrational x in [0,1), its decimal digits are all in some adjacent pair {j,j+1}, 0<=j<=8, iff

    (10^k−1)x mod 1 ∈ E  for every k≥1.

The pair is determined by j=floor(9x). Thus the {6,7} tail property at a cutoff N is exactly the single-anchor condition with x={10^N π} and j=6. The other pairwise lag tests follow automatically. No separate testing of all pairs is required.

Necessity follows by subtracting two shifted binary-digit tails. For sufficiency write the signed digits of u=(9x mod1) in E as δ_i. Signed digit series with coefficients of absolute value at most 3 have the following uniqueness test: a nonzero leading integer coefficient has magnitude at least 1 times its place value, while the later terms have total magnitude at most 3/9 times that place. In particular representations with coefficients in [−2,2] cannot agree with an E-address unless their coefficients do.

Let v_k=(10^k−1)x mod1 and let T be the signed-digit shift on E. The congruence
    v_k = v_(k−1)+T^(k−1)u mod1
holds by the geometric series identity. If both terms are in E, their ordinary sum is in [−2/9,2/9]; equality modulo1 to a member of E is therefore literal equality. By induction and the uniqueness test, the signed digits of v_k are exactly the sliding sums δ_i+...+δ_(i+k−1). If every v_k belongs to E, all sliding sums, for every starting point and length, have magnitude at most 1. The partial sums P_0=0,P_i=Σ_(t<=i)δ_t occupy two adjacent integers (one if u=0). Subtract their minimum b to get ε_i=P_i−b∈{0,1}, including ε_0. Then δ_i=ε_i−ε_(i−1) and telescoping gives
    u=(9/10) Σ_(i≥1)ε_i10^(-i) − ε_0/10.
As 9x differs from u by an integer n,
    x=(n−ε_0)/9 + (ε_0+Σ_(i≥1)ε_i10^(-i))/10.
This is exactly a translate by j/9 of C; for irrational x in [0,1) there is no endpoint ambiguity and j=floor(9x). The formula explicitly recovers the digit word.

A finer statement: if v_1∈E but some anchor lag fails, the **first failing k** equals one plus the minimum distance between consecutive nonzero signed digits δ which have the same sign. An interval containing no such consecutive pair has alternating nonzero signs and sum in {−1,0,1}. Conversely the two endpoints of the earliest nonalternating adjacent nonzero pair give sum ±2 on their shortest interval. For every smaller k the sliding sums are allowed, and at this first violation there can be no hidden decimal carry, by the uniqueness test. If v_1 itself fails, the first failing lag is simply 1.

This turns the user's two-digit-tail target into a signed first-hit problem: for every proposed late cutoff N, either its phase j is wrong, or some anchor lag fails. That is an exact deterministic certificate, stronger than a merely sufficient forbidden window.

## 2. A four-vertex transition graph on the digits of 81x

If x=j/9+C_ε is irrational, let y={9x}, whose digits are 9ε_i. Then the decimal digit of z={9y}={81x} at position i is the following exact bijective two-bit code:

    00 -> 0 ; 01 -> 8 ; 10 -> 1 ; 11 -> 9.

Indeed the four two-digit cylinders of y lie respectively in [0,.01], [.09,.10], [.90,.91], [.99,1]; multiplying by 9 and reducing mod1 gives the four first digits listed (irrationality excludes the endpoints). Consecutive output symbols must therefore be edges in the directed overlap graph
    0 -> 0,8
    8 -> 1,9
    1 -> 0,8
    9 -> 1,9.
This has four labels and eight directed transitions including the two constant loops. It is a directed de Bruijn graph on two-bit states, NOT a four-vertex tournament. It recovers the entire binary word via overlaps, hence the number of length-n factors of z equals the number of length-(n+1) factors of the binary input.

Conversely a tail satisfying this graph determines a unique binary stream and a preimage in D=9C for multiplication by 9. The two integer phase marks floor(9y) and floor(9x) identify the corresponding actual lifts rather than any one of nine periodic translates.

**Concrete π-specific sufficient test:** prove that the decimal expansion of 81π contains infinitely many occurrences of a forbidden pair, for example 88 or 11. This implies π cannot have any eventual adjacent-digit tail, and therefore proves the requested 6/7 statement. It involves just a two-digit event in a rational multiple. The converse requires the phase marks, as noted. Presently the infinite test for π is unproved.

## 3. No hidden mergers under powers of nine

For D=9C, every map y -> {9^r y}, r>=1, is injective except that endpoints 0 and1 coincide. In fact if a difference d of points in D belongs to (1/9^r)Z, then e=d/9 belongs to E and is rational of denominator a power of 3. For reduced denominator 3^a, a<=2, E's bounds allow only 0,±1/9. If a>=3, multiplication by 10 acts on the units of Z/3^a with orbit exactly the residue coset modulo9: the order of 10 is 3^(a−2) by the binomial lifting of 10=1+9. Such a coset contains a residue strictly in (3^a/9,8·3^a/9), contradicting the invariance of E under the signed digit shift. Hence d=0 or±1.

All these multiplication maps commute with x->10x mod1. On D with endpoints identified they are topological embeddings into the circle, retaining its full shift information at every level. The first transform above is thus the beginning of a sequence of genuinely lossless (on this marked set) arithmetic operations, not an argument that a scalar digit histogram determines the original real.

## 4. Modern metric controls stronger than both manuscript conclusions

Use the uniform Bernoulli measure on the 6/7 Cantor set, after an arbitrary prescribed finite decimal prefix. It is a non-atomic, separated self-similar measure. In [Kleinbock–Lindenstrauss–Weiss, On fractal measures and Diophantine approximation, Proposition 7.10 and Theorems 2.1–2.3](https://people.brandeis.edu/~kleinboc/Pub/friendlyjournal.pdf), this is a friendly measure, and for almost every sample its Mahler and Koksma exponents satisfy w_d=w_d^*=d simultaneously for every d. In particular irrationality exponent two and optimal S-type one coexist with missing digits. The Veronese pushforward is extremal in every fixed dimension, so by Dirichlet its uniform simultaneous exponent in dimension d is exactly 1/d; the conic d=2 is precisely the numerical exponent tested in Barez's second preprint. This is a metric property, not the asserted E-value field classification itself.

The same samples can be required to be normal in **every integer base multiplicatively independent of 10**, by [Algom–Baker–Shmerkin, On normal numbers and self-similar measures](https://arxiv.org/abs/2111.10082), or the earlier [Hochman–Shmerkin fractal equidistribution theorem](https://arxiv.org/abs/1302.5792). Each integer base not a power of 10 is multiplicatively independent of 10, so even normality in all those other bases is compatible with the 6/7 restriction.

And the decimal subword complexity can be maximal on its alphabet, p(n)=2^n for the tail, simultaneously in all lengths by independence on disjoint blocks. More sharply, let R_n be the first number of starting positions of the tail at which a length-n block repeats. For independent fair binary digits,

    lim log_2(R_n)/n = 1/2 almost surely.

For any pair of starts the equality of n bits has probability 2^(-n), even if they overlap: the equality graph on n+gap consecutive positions consists of gap chains (or disjoint matching edges for nonoverlap) and imposes exactly n independent equalities. The union bound at N=2^((1/2−ε)n) is summable over n. Conversely the floor(N/n) disjoint length-n blocks must collide except on an event of probability at most exp(−floor(N/n)(floor(N/n)−1)/2^(n+1)). At N=ceil(2^((1/2+ε)n)) that too is summable. Borel–Cantelli gives the stated scale, and a countable intersection gives every ε. In particular even the separated-scale linear-start repetition obstruction of the proposed e paper has nothing to attack for almost all these tails: their first repetition lies exponentially far away.

All these full-measure conditions coexist in each prefixed cylinder. They do not claim the samples equal π or are E-values. They establish that neither the numerical Mahler bounds, the conic exponent, maximal information within the two digits, nor even every independent-base normality result would inherently contradict an eventual 6/7 tail. A successful analytic route must use the actual period identity determining π to force failure of the anchor-star condition, or a forbidden transition of 81π.

## Archive splices

- [Rational Collatz cuts and Cantor doubling rigidity](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/research/collatz-rational-mantissa-threshold-cantor-classification.md) uses an explicit carry between two phase reads to turn a Cantor condition into actual digits; here the sliding-sum observer is the corresponding exact carry inversion.
- [Rule 30 three-step guard renewal](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/research/rule30-one-step-right-guards-fibonacci-monoid.md) distinguishes the true marked predecessor pair from an unresolved output. The four-state graph of 81x retains just the overlapping bits needed to read the real digit stream.
- [Nine-ticket Ferrers Cantor tube](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/research/gilbreath-ferrers-nine-ticket-boundary-cantor-tube.md) replaces arbitrary address lengths by a fixed-letter boundary description and separates the two lobes. Here the signed set E and the anchor-based integrated two-letter set C likewise encode different boundaries, and the exact phase mark is necessary after quotienting.

No proof of the π statement is claimed. The next falsifiable targets are a π-specific late forbidden overlap of the four-state graph or a finite anchor lag leaving E at every candidate cutoff; the metric controls explain precisely why proving a numerical irrationality or subword exponent by itself does not supply either.
