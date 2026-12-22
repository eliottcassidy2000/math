# Pi's eventual 6/7 decimal tail: sharp sum-veto classification and a rational approximation target

2026-12-22. User supplied two preprints. I read the PDFs, not the unrelated results with similar identification numbers:
- [Sayed Barez, Mahler's classification in the algebraic closure of the field of E-values](https://hexagonmath.org/2612.05855v1), especially Theorems 1–2 and simultaneous Padé/exterior-product machinery.
- [Sayed Barez, The digits of e and finite automata](https://hexagonmath.org/pdf/2612.05926v1), especially Lemma 2, Proposition 3, Theorem 1 and Corollaries 4–5. Both are proposed AI-generated preprints, not independently verified results here. The second uses repeated words of linear length relative to their index and a separated-height product theorem. Its exponential parameter is rational nonzero; it does not show π is an E-value or that a decimal alphabet of cardinality two is impossible.

## 1. Sharp all-modulus theorem for the decimal Cantor set

Let C = {Σ d_j10^(−j) : d_j∈{6,7}}. Equivalently C=2/3+{Σ ε_j10^(−j):ε_j∈{0,1}}. For positive integer Q define the marked rational-grid gap

    δ(Q)=min_{x∈C} ||Qx||,

where ||·|| is distance to the nearest integer. Then for ALL Q

    δ(Q) ≤ 1/3, and equality holds iff Q is a sum of TWO powers of 10,
    allowing the same power twice.

Proof. Evaluate x0=2/3 for the upper bound. Equality implies all Qx mod1 lie in [1/3,2/3]. Hence Q≡1 or2 mod3. If Q≡1 mod3, the endpoint x0 is mapped to 2/3; increasing x0 by 10^(−j) (still in C) for large j gives a point just above 2/3, contradiction. Thus Q≡2 mod3, with anchor Qx0 mod1=1/3.

For each j≥1 the individual increment r_j={Q/10^j} must then lie in [0,1/3], since the single marked digit flip is allowed. More generally every finite set of flips must keep the sum of increments modulo1 in [0,1/3]. By induction the sum without reducing modulo1 is itself ≤1/3: adding an increment ≤1/3 to a previous sum ≤1/3 cannot wrap through 1, and any overshoot violates the allowed interval. Thus Σ r_j≤1/3.

Write Q=Σ_l q_l10^l in decimal. Exchange the finite digit sum and convergent geometric tails to obtain the exact carry identity

    Σ_(j≥1) {Q/10^j} = Σ_l q_l / 9 = s_10(Q)/9.

So s_10(Q)≤3, and since s_10(Q)≡Q≡2 mod3 it equals 2. Conversely, for a decimal digit sum of 2 the same identity puts all the increments in a single no-wrap interval of total length 2/9 from anchor 1/3. Thus the theorem is sharp, and no other positive integer multiplier is as strong a uniform single-modulus veto. A decimal digit sum of two is exactly Q=10^a+10^b.

Three simple further exact tariffs via the no-wrap range:
    s_10(Q)=1 ⇒ δ(Q)=2/9;
    s_10(Q)=2 ⇒ δ(Q)=1/3;
    s_10(Q)=5 ⇒ δ(Q)=1/9.
In the last case the starting anchor is 1/3 and total increment5/9, taking values in [1/3,8/9], both endpoints attained. There can be other positive gaps for other Q; this is not their full classification.

## 2. Sum-veto graph and converse

For a real ξ write x_n={10^n ξ}. An eventual {6,7} tail implies for all n,m sufficiently late

    ||(10^n+10^m)ξ|| ≥ 1/3.

Conversely, if all such pairs, INCLUDING n=m, satisfy the inequality beyond N, each x_n belongs to [1/6,1/3]∪[2/3,5/6] by the diagonal condition. A pair with one in each component would have sum in [5/6,7/6], so its distance to an integer is at most 1/6. Hence every late x_n lies in the SAME component. In the upper component, digit8 is impossible because the following tail would fall in [0,1/3]; the only possible digits are 6 and7. In the lower component digit1 is impossible because its following tail would lie above 2/3; the only possible digits are 2 and3. These are mirror Cantor sets. (Endpoint ambiguities cause no issue for irrational ξ.)

Thus the graph of late shift-pairs with an edge when the sum distance is <1/3, loops included, has an exact empty-subgraph classification: it is eventually empty iff the decimal tail eventually uses only {6,7} OR only {2,3}. This is a two-shore incidence test, complementary to [Euler's lag-difference gap](https://github.com/eliottcassidy2000/math/commit/b6cfa75a789ef9bd8fcff650f6b5d46451d3f0f7). Proving arbitrarily late bad sums suffices to exclude BOTH alphabets. Proving all such sums good would conversely imply one of the two tail restrictions, not ordinary normality.

## 3. A concrete Padé/continued-fraction target

Suppose π has an eventual {6,7} tail starting at shift N. For every n≥N and d≥0, hence every Q=10^n(10^d+1), the preceding theorem implies

    |π−p/Q| ≥ 1/(3Q) for every integer p.

If a reduced rational approximation a/q has q dividing Q, the same lower bound holds for a/q. In particular let q=2^u5^v q0, gcd(q0,10)=1. If 10^d≡−1 mod q0 (a decadic anti-period), then q divides 10^max(N,u,v)(10^d+1). A continued-fraction convergent a/q satisfies |π−a/q|<q^−2. Consequently the following is a sufficient, specific target for proving infinitely many digits outside {6,7}:

    infinitely many convergent denominators q with a decadic anti-period d,
    q²/[10^max(u,v)(10^d+1)] unbounded.

If true, for any fixed N one obtains Q<q²/3 eventually along that family, a contradiction. For coprime q this means an anti-period shorter than roughly twice the decimal logarithm of q, with unbounded slack. The exact same reasoning applies to the digit-sum-five family with the weaker 1/9 constant. This connects Padé approximants to a specific odd multiplication-table winding condition. No such infinite family for π has been proved here. Generic irrationality estimates and random denominators do not provide it.

## 4. Why the two supplied sources need a stronger, number-specific bridge

The first preprint proposes S-number bounds over an E-value field; the second proposes superlinear complexity and nonautomaticity for e^ρ. Neither entails an alphabet of size ≥3. In fact the fair Bernoulli missing-digit measure on C satisfies an open set condition and is friendly. [Kleinbock–Lindenstrauss–Weiss, Proposition 7.10](https://people.brandeis.edu/~kleinboc/Pub/friendly.pdf) then implies almost surely w_d=w*_d=d for every degree d, giving type 1. By independent disjoint digit-block trials, every binary word occurs almost surely, so p(n)=2^n. In addition the natural Cantor measure is ×10-ergodic with positive entropy; the [Hochman–Shmerkin equidistribution theorem](https://arxiv.org/abs/1302.5792) gives normality in every integer base multiplicatively independent of 10, simultaneously by countability. In particular even base16 normality would NOT exclude a decimal two-digit tail. These are established general theorems applied to this set, not statements about π's actual digits. This provides a strong reason not to spend all effort on generic approximation exponents or binary BBP normality.

## Archive routes

- [998001 decimal complement lift and digit-cube basin](https://github.com/eliottcassidy2000/math/commit/06decbb056fc2cff265ba0a9caa1ac9efd5671c1): sum of all fractional carry registers equals one digit-sum statistic.
- [Decimal complement to an antipodal 64-tiling clock](https://github.com/eliottcassidy2000/math/commit/40aaa6ec4e78d541b0fec28366e03f4ca14facd0): the anti-period complement here is the literal archimedean opposite endpoint.
- [Machin-prime dyadic norm obstruction](https://github.com/eliottcassidy2000/math/commit/c1bad095267aa3ba386625f76f2d75fc5a570aae): the target is not merely good approximants but simultaneous small height and specified smooth/anti-period denominator.
- [Erdős's marked lag estimate](https://github.com/eliottcassidy2000/math/commit/5e3c777d96c14f85b3dfaa7fc41a80605f03098b) and Riemann's subgroup sums suggest a complementary difference-screen family. The single-modulus gap here is exactly classified at its optimal value, with no assumption on distribution.

The open step remains finding arbitrarily late actual π-specific vetoes, or an infinite suitable approximant family. Neither paper alone nor this finite exact digit theorem proves the desired statement.
