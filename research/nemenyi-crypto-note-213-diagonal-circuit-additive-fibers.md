# Sharp additive-fiber coverage for a marked diagonal circuit

Second pass on [note 213 additive basis](https://github.com/anthropics/crypto-notes/tree/main/notes/000213-additive-basis-conjecture-proof), considering a specific repeated circuit, independently of its basis-transfer argument.

In (Z/mZ)^n take a_i copies of e_i and b copies of e_1+...+e_n, with 0≤a_i,b≤m−1. Let R(x) be the number of distinct coefficient vectors (not the number of labeled subsets) representing x. Then

min_x R(x)=max(0, 1+Σ_i a_i+b−n(m−1)),
max_x R(x)=1+min(b,a_1,...,a_n).

In particular all group elements are subset sums iff Σ a_i+b≥n(m−1), for EVERY modulus m including composite. At the threshold there is a target with a unique coefficient vector. This is a sharp one-circuit analogue of the additive-basis result, not a theorem about arbitrary bases.

Proof. Once the diagonal coefficient t is specified, all other coefficients must be x_i−t modulo m and are uniquely determined, since their allowed ranges are shorter than m. Therefore R(x)=|[0,b]∩∩_i (x_i−[0,a_i])|, an intersection of cyclic intervals. Their complementary intervals have lengths m−1−b and m−1−a_i. By the union bound the intersection has cardinality at least max(0,m−total complement lengths). This bound is attained: starting just after the fixed diagonal complement, place all other complement intervals successively around the circle. They form a disjoint concatenation until a full circuit is covered; if lengths exceed a full turn, the union is already the full circle. Every placement is realized by an independent choice of x_i. For the maximum, align all allowed intervals at the same left endpoint; they then have intersection equal to the shortest interval. This proves both formulas.

A general same-size arbitrary-subset comparison follows from the same union bound, but equality requires an actual packing or covering by translates, not just their lengths. Consecutive coefficients provide precisely that geometry. For instance n=3,m=5: a=(3,3,3),b=3 gives total 12, all 125 points covered, minimum one and maximum four coefficient vectors. Replacing one of the four multiplicities by 2 forces a hole.

Verification: every multiplicity tuple and target for m∈{2,3,5,7}, n=1,2,3, 3713 multiplicity banks, no mismatch.

Three roots:
- [Off-center projective star distance](https://github.com/eliottcassidy2000/math/commit/803a974d45224b48898c8ce0ca13a28ddb88c4fa): a named center parameter links all physical directions.
- [Modular margin/cut solver](https://github.com/eliottcassidy2000/math/commit/754aa2bc145590fd3bc0873ff9e104f242676299): margins become intervals only after named orientation coordinates are fixed.
- [Consecutive divisor-bank optimality](https://github.com/eliottcassidy2000/math/commit/72651a885fabd7e395f3f5160f3a025418677ec7): consecutive packets achieve an overlap extremum simultaneously, rather than relying on a scalar count alone.
- [Three-shore tournament triangle matrix factorization](https://github.com/eliottcassidy2000/math/commit/a7b800c1b5fd1189d787a5d686017bb7db23a7f4) distinguishes arithmetic multiplicity from Boolean existence; the interval intersection counts both in this additive circuit model.
