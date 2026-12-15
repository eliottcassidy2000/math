# Exact synchronized index on a selected 2-power class coset

**Scope.** This extends the [signed ideal-class budget for four-flag comparisons](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6eed693885f7077380eac90dfed0e871153298b4/sources/project11-synchronized-indices-ideal-class-sign-budget.md) and the [cyclic and small-chart calculations](https://github.com/eliottcassidy2000/math/commit/15fef459b2255ab55d4f9cdf128af4ee6a2239e2) to arbitrary finite abelian class groups and a specified coset of **any** 2-power subgroup inside one genus. The arithmetic application is to equal scalar indices of individually allowed transporters, not to equal transporters or to an object selected in Lean. The released [M99878](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M99878.lean#L19-L32) proves the metric midpoint and step formulas, which do not observe this class coset.

## Exact signed length in an arbitrary abelian group

Write A additively. Let H≤2A with |H|=2^d and take S=a+H. Let k be the least length of a word g₁,…,g_k whose signed sums contain S. For d≥1:
```
k=d       iff  2a ∈ H but 2a ∉ 2H;
k=d+1     otherwise.
```
For a single point k=0 if a=0 and k=1 otherwise. The two failure modes for a perfect bank are distinct: either the target coset is not stable under inversion (2a∉H), or it is stable but contains a self-inverse class (2a∈2H).

**Lower bound.** At length d exactly 2^d sign words are available, so the signed-sum map would be a bijection onto S. Negating every sign is fixed-point-free for d≥1 and negates the class. This forces S=−S and prohibits any self-inverse member. More generally with any nonempty word and any target S, the number of required vertices is at least |S∪(−S)| plus the number of self-inverse elements of S∪(−S): a self-inverse image must absorb both complementary vertices. This strengthened counting test is the combinatorial link to the [archived converse/class inversion dictionary](https://github.com/eliottcassidy2000/math/blob/789ab10867d5d151895529a5b5793f7ffd3485e5/05-knowledge/results/binary_information_class_groups_largest_anomalies_20261017.md). It only transfers the involution constraint, not a common tournament or arithmetic object.

**Upper bound for the perfect bank.** If 2a∈H\2H, take an index-two subgroup L≤H missing 2a, obtained from a separating character of H/2H. Build a perfect binary subset-sum basis h₁,…,h_(d−1) for L by choosing one representative at each index-two step of a subgroup chain. Set h_d=2a−Σ_{i<d}h_i outside L. The full subset sums now run through H bijectively, with total 2a. Lift each h_i to 2g_i=h_i since H≤2A. The sum of the lifts differs from a by an element of A[2]; adjust one lift by that torsion element. The signed sums become exactly a minus the subset sums of the h_i, a bijection onto a+H.

**One extra factor always suffices.** Take a binary subset-sum basis of H, lift it, and append the closing class a−Σg_i. Keep the closing sign positive and let all other signs vary. This realizes the required coset, even if the negative closing branch also produces a second coset inside the same genus.

The signed-class norm theorem converts this into precise exponents for the common least scalar index in the avoidance problem: if rational primes up to y are prohibited, the common component index is asymptotic to y^(2d) in the perfect case and y^(2d+2) otherwise. This uses the [prime-in-ideal-class input of the signed-class theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6eed693885f7077380eac90dfed0e871153298b4/sources/project11-synchronized-indices-ideal-class-sign-budget.md), not an equidistribution claim about any Lean-selected chart. Choosing distinct split primes attains the same leading asymptotic.

## Example with exact finite scalars: discriminant −164

The [LMFDB class group](https://www.lmfdb.org/NumberField/2.0.164.1) of Q(√−41) is C₈. The reduced forms are
```
(1,0,41), (2,2,21), (3,±2,14), (5,±4,9), (6,±2,7).
```
The odd integers represented by the first two forms and by the class pair (5,±4,9) are 1 mod 4; those represented by (3,±2,14) and (6,±2,7) are 3 mod 4, by direct substitution. This odd-norm character is multiplicative on ideals prime to 2, so it marks the two genera. There is exactly one non-self-inverse pair in the even genus, namely ±2 in C₈, represented by (5,±4,9). For y≥41, let P be the first split prime above y in the odd genus and Q the first prime above y in that ±2 pair.

* All four **odd** classes synchronize with two factors. A two-factor word covering that genus must consist of one odd class and one class ±2. An even summand 0 or 4 duplicates a signed value, whereas an even summand ±2 gives four distinct values with any odd class. Thus the minimum norm among two-factor words is P Q.
* All four **even** classes need three factors. A minimizing three-factor word must have two odd classes and one class ±2: with all-even masses the support stays in one residue class mod 4, and adding 0 or 4 to two odd masses only translates at most three distinct outcomes. With ±2, either pair of odd classes covers all four even values, by direct enumeration of the two odd inverse-orbits. Repeating P is allowed, so the smallest norm among three-factor words is P² Q. If a squarefree norm is required, replace P² by the product of the first and second odd-genus split primes above y.

For all sufficiently large y, P Q<y³ and P² Q<y⁴ by the same prime theorem, so words of larger length cannot improve these formulas. They also apply at any tested cutoff satisfying the displayed inequalities. At y=1000, P=1019, Q=1021, and the respective minimal determinants are **1,040,399** and **1,060,166,581**. The comparable ambient indices are their squares, not their product. The first grows as y⁴, the second as y⁶. This gap persists although the target cosets have the same size and differ by a single genus translation.

[Finite replay](../04-computation/project11_signed_class_coset_complement_replay_20261215.js) enumerates signed banks on ten finite group/subgroup choices, and verifies the prime/form computations. The actual arithmetical lesson is to preserve the class of the chosen ordered comparison relative to inversion before batching equal-index requests. Neutral scalar averaging forgets precisely this distinction.

**Companions.** The [simultaneous full-genus proof](https://github.com/eliottcassidy2000/math/commit/be8f8e27082e25fcbbed35d45964daec21193d09) uses an order-two quotient induction. The present coset theorem also handles a proper H inside 2A, where inversion can fail to preserve the coset at all, and gives explicit least-index products in discriminant −164. In the [selective unit-check follow-up](https://github.com/eliottcassidy2000/math/blob/dfb95368836dbeea34b57627c867ba6fe37cbefe/research/project11_discriminant164_optimized_local_query_budgets_20261215.md), the same genera have optimized cutoff-query costs on the square-root and cube-root scales, respectively.
