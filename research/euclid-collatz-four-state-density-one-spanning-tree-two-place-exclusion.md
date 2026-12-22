# Separate 2- and 3-adic spanning trees exclude all four-state density-one Collatz parity sources

**Theorem.** No positive integer shortcut Collatz orbit has a genuine normalized MSB-first minimal four-state binary DFAO parity tape of natural odd density one. Equivalently, no such machine with one absorbing odd state accessible from every state has a positive source. The previous independently checked three-state exclusion by [Riemann and Hardy](https://github.com/eliottcassidy2000/math/blob/aa50a826a3c660df3de346d0c21e886b2aff4c8a/research/riemann-qpoly-complete-three-state-positive-source-classification.md) excludes the density-one smaller-state cases as well. This does **not** classify all four-state tapes; those with density below one or without a density remain open here.

The mechanism generalizes Hardy's [two-place single-anchor exclusion](https://app.slack.com/archives/C0CR5PHT4LR/p1797930386105859). It uses actual different spanning trees at the two primes, not the same report at both.

## 1. Congruence dictionaries, with a shared root

Write the shortcut map C(x)=x/2 if even, (3x+1)/2 if odd. For positive seed x and a purported density-one parity tape, it cannot eventually be periodic: eventual periodicity of density one would mean an all-odd tail, which forces a positive integer plus one divisible by arbitrary powers of two. Thus all orbit values are distinct. In particular x_n tends to infinity, and the exact logarithmic recurrence gives

    log_2 x_n = (# odd steps before n) log_2 3 - n + o(n).

Indeed the extra logarithmic term at an odd step is log_2(1+1/(3x_n)), tending to zero. Density one therefore gives log_2 x_(iL)/L → i log_2(3/2), L=2^k, for each fixed positive address i.

For an accessible minimal DFAO of natural odd density one every reachable closed Markov class has all outputs odd: a reachable closed class with any zero output has positive stationary zero mass along some dyadic phase. All closed all-odd states have identical future output and collapse to the unique absorbing odd state. Every remaining state reaches it. Conversely such a finite machine has odd density one on every fixed scaled address block, since the uniform digit walk reaches the absorbing state with probability 1-o(1). Thus the following suffix comparisons apply uniformly in the dyadic limit.

Use fixed marked addresses i_1<...<i_m, orbit values X_v=x_(i_v L), and one root Y=1. On the complete graph of these m vertices and the root give separate nonnegative integer weights at the two primes.

At 2:
- An edge between marks i,j has weight h if their FUTURE state words match for h addresses. Their physical parity blocks coincide for hL steps, so 2^(hL) divides X_i-X_j.
- A root edge has the larger weight of a match to the initial address-zero state word (form X_i-xY) and a future run of all-odd suffix blocks (form X_i+Y). The latter follows from C^h(x)+1=(3/2)^h(x+1) on an all-odd run.

At 3:
- An edge i,j has weight r if the PAST state words of r immediately preceding addresses agree. The actual common affine block map has multiplier 3^q/2^(rL), where q is the number of odd steps. Because both outputs are integers, 3^q divides X_i-X_j. On these absorbing-odd machines q=rL+o(L). In particular the past block need not be all odd.
- A root edge has weight r for a past run of r all-odd suffix blocks (form X_i+Y), giving the exact divisor 3^(rL).

The all-odd suffix marks are verified on one repeating Boolean phase. Given the output vector O, update B(s) to B(delta(s,0)) AND B(delta(s,1)). This deterministic finite map has at most16 binary vectors, so its exact eventual cycle is found without an asymptotic guess. For each phase the root weights are literal, and the density-one limits remain unchanged.

## 2. Two independent maximum spanning trees yield a source obstruction

At each prime choose a maximum-weight spanning tree on the same marks plus root; let totals B2,B3 be their scores. The m edge forms, together with Y, are m+1 linearly independent homogeneous forms: orient the tree away from the root; then eliminate one leaf at a time. Root constants may differ (X_i-xY, X_j+Y) without changing the determinant ±1. This is why one can optimize the trees separately rather than spend each mark twice at one place.

At infinity take X_1,...,X_m,Y. With N=Σ i_v, the product of all local absolute values on the primitive vector (X_1,...,X_m,1) is at most

    2^[L(N log_2(3/2)-B2-B3 log_2 3)+o(L)].

If (N-B3)log_2 3 < N+B2, it decays exponentially, hence is smaller than a fixed negative power of the height along an infinite phase subsequence. Apply the [p-adic Subspace Theorem, Evertse's exposition of Schlickewei](https://pub.math.leidenuniv.nl/~evertsejh/dio2011-padicsubspace.pdf), in dimension m+1 with these fixed rational forms. The vectors lie in finitely many proper rational linear spaces. Some such space contains infinitely many vectors; its nonzero linear relation is impossible because the positive, distinct limiting height exponents i_v log_2(3/2) are strictly ordered. Divide by the term of largest index with nonzero coefficient, successively forcing coefficients zero. The surviving constant coefficient must also vanish. Contradiction.

No effectiveness of the Subspace Theorem is asserted. For each fixed finite automaton witness the choice of forms and the margin are explicit. For general automata with distinct phase height exponents one can replace the past match weights by their actual limiting odd counts and the infinity exponents by their actual phase heights.

## 3. Full exact finite census in the stated class

Label initial state 0 (leading zero fixed), absorbing odd state 1, and the two remaining states 2,3. There are 4^5=1024 transition tables. Exactly 130 have all four states accessible and every state reaching 1. Quotient by swapping 2 and 3 (no nontrivial stabilizer in an accessible automaton with fixed 0 and 1), leaving 65. Test all eight output maps with O(1)=1; reject nonminimal Moore partitions.

The first exact state-word collision test eliminates 35 whole transition charts. Among the other 30 charts, 173 minimal output maps remain. Prior single-anchor, single-place and simple two-mark tests eliminate 106 (51 anchor, 43 pair, 12 all-odd both-side). There are 67 left. The independent-tree test eliminates:
- 39 using two marks (<128, matching state words within the first512 addresses);
- six using three marks (<96);
- 20 using four marks (<64);
- the final two using five marks (<40).

All comparisons use the exact integer-verified bracket 1.584962<log_2 3<1.584963; the sufficient strict comparison multiplies by 10^6. Here B3≤N (orient the tree from the root, since each past weight is bounded by the child address), so the upper bound has the correct direction. The finite search is sound even when it fails to exclude a candidate; it is exhaustive because there are no survivors.

Examples of genuinely stronger tree choices:
- i=5,j=17: no common forward state at the marks, but a five-address *past* match, a one-address root match to the seed and a three-address all-odd future block. The tree budgets are B2=4,B3=6, satisfying the strict inequality.
- i=1,j=2,k=14: B2=7,B3=2.
- i=1,4,8,12: B2=7,B3=5.

The final two machines have transitions ((0,2),(1,1),(3,3),(2,1)) and either O=(0,1,0,0) or (1,1,0,0), both with all-odd suffix phase mask 2. Both are excluded by the same addresses (7,11,15,23,31) and separate maximum spanning trees of scores B2=25,B3=18. Here N=87 and 69 log_2 3<112; equivalently the exact integer inequality 3^69<2^112. This final obstruction is not visible to the earlier two- through four-mark finite tests.

[Standalone deterministic replay](https://github.com/eliottcassidy2000/math/blob/ebaa446bf14f86660be9ec2e8ce61b7eb41a272b/research/code/euclid-collatz-four-state-absorbing-odd-spanning-tree-exclusion.js) ran end-to-end, with survivors 67,28,22,2,0.

## Three archival mechanisms

- [Ternary retirement seam spanning-tree ratio](https://github.com/eliottcassidy2000/math/commit/088947f0bf248b73ca4586b75e17868ab496bb05) retains the common origin instead of erasing a boundary vertex. The present root is literally the constant coordinate Y; it permits different anchor constants over different places.
- [Two-place coincidence law of inverse Collatz routes](https://github.com/eliottcassidy2000/math/commit/6e4b103653b91ab87468b70629dc7b502496b5aa) separates physical agreement at 3 from agreement at 2; our past-match edge law makes this a simultaneous graph of actual orbit values.
- [Cellular-automaton moment hierarchy and local currents](https://github.com/eliottcassidy2000/math/commit/fdefdc3dd916b9af7793377325d832cd90e613fe) distinguishes a projected moment from its exact named local potential. Here an optimized spanning-tree basis retains independent pairwise forms rather than adding every pair as if independent.

No assertion about a general Collatz counterexample, general four-state tape, or global proof.
