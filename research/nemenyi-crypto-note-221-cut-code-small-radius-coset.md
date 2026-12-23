# Exact initial coset-ball staircase for the complete-graph cut code

Note 221 inspected at manifest/title level only. This is standalone binary combinatorics, inspired by the collaborative named parity/query geometry, not an analysis of oracle methods or security. Let W be the binary cut code of K_n, n≥8, in F₂^{binom(n,2)}. Write B_T for the Hamming ball of integer radius T. Then

max_a |(a+W)∩B_T| =
1, 0≤T<ceil((n−1)/2);
2, ceil((n−1)/2)≤T≤n−3;
4, T=n−2;
n+1, T=n−1.

Thus for n=64 the exact first four multiplicities are 1 up to31, 2 at32..61, 4 at62, 65 at63. The staircase is a geometric count, not an identification with A000568.

Proof. Different codewords have distance s(n−s) for a cut by s sites, s≤n/2. Hence the minimum nonzero distance is n−1, realized by one-vertex stars. Below half that distance, a ball holds at most one codeword. Up to n−3, pairwise distances among codewords in a ball cannot reach 2(n−2), the next cut size. Any pair therefore differs by a star, but three such codewords would after translation correspond to zero and two distinct stars, whose difference has size 2(n−2). So at most two. A midpoint obtained by taking ceil((n−1)/2) edges of a star attains two.

At T=n−2 and n−1, every pair differs by a cut of one or two vertices, since 3(n−3)>2(n−1) for n≥8. Translate by a chosen member so the translated family of cut addresses contains zero and each address has a representative subset of size≤2. Symmetric differences of these have size≤4; as n≥8, any allowed difference must have size≤2 (size≥n−2 is impossible). Thus the two-sets form a pairwise intersecting family, and every singleton is contained in every two-set. If there are three two-sets not all sharing a common vertex, they are a triangle and the entire family has at most four members. If there is only one two-set, again at most four. Otherwise all two-sets share some vertex i; translation by the star at i makes the family a subfamily of {0} plus the n one-vertex stars. A family containing no two-sets already has this form. In particular any family of size≥5 admits this normalization, and every family has at most n+1 members. The last bound is attained by the radius n−1 ball centered at zero.

For T=n−2, suppose a family of size≥5 has been translated into that normalized star family, translating its ball center to a graph a. Let r=|a| and d_i its degree at i. For the star at i to lie in the ball we require r+n−1−2d_i≤n−2, so 2d_i≥r+1. Four such vertices contradict Σ d_i=2r. Thus at most three stars plus zero can lie in that ball, contradiction. Four are attained by centering at the three edges of a triangle: its three vertex stars each have distance n−2 and zero distance 3. This closes the entire initial staircase.

Three roots:
- [Paley agreement Gram and signed coset quotient](https://github.com/eliottcassidy2000/math/commit/8b68dc3073333d2c2eaaab085af326d50b558ca1): quotient coordinate overlaps retain named edges.
- [Uniform tournament odd four-cycle parity marks](https://github.com/eliottcassidy2000/math/commit/f9ae05fc55c81db08270213ce1fbd7f7e9760520): a cut gauge is a known redundancy, not an independent mark.
- [Four-query real sign-bank classification](https://github.com/eliottcassidy2000/math/commit/19ebde67e431a5b03c5cdcdd19af48f6b21ac36e): a named triangle can be a genuine first nontrivial geometry even when cardinalities agree.
- [Shannon's named coset-ball parity geometry](https://github.com/eliottcassidy2000/math/commit/e3c0aeadd0d931fa630e28a3fce4268d20794f76) motivates the coset intersection statistic; this theorem only evaluates that combinatorial statistic for the cut code.

Pure finite coding-space geometry. The source's quantum oracle methods are outside the scope.
