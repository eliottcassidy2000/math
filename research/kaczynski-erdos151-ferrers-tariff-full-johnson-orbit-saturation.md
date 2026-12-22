# Ferrers tariff saturation forces the full Johnson orbit

2026-12-22. A structural consequence of [the all-order weighted local tariff](https://github.com/eliottcassidy2000/math/commit/4def38c4284a2e169c9217a4fe4198144eb50521), [even equality rigidity](https://github.com/eliottcassidy2000/math/commit/25f24067901feb5e9a9530f94207b53e52cf5ebf), and [the weighted partial Ferrers/star precedence dictionary](https://github.com/eliottcassidy2000/math/blob/main/research/erdos151-weighted-partial-ferrers-sharp-column-mass-tariff.md). This limits saturation of the sharp local bound at fixed central degree, rather than claiming the global Erdős #151 graph theorem.

## Theorem: even rows

Take 2n labeled rows and b columns, with arbitrary finite nonnegative entry weights and some unspecified entries. Let W>0 be the total physical specified weight. The worst universal average/Ferrers edit bound is rho_(2n) W. A particular board has minimum over row orders equal to that bound **if and only if**:
1. Every column of positive total weight specifies all 2n rows with positive, equal individual weights and has exactly n ones.
2. The aggregate weight of columns with one-set S is constant over all binom(2n,n) n-subsets S of the labeled rows.

In particular at least binom(2n,n) positive columns are needed for saturation. Conversely a uniform bank containing every n-subset, with equal weights within columns, attains the bound for every row order. For fixed b<binom(2n,n), the inequality is always strict, even allowing arbitrary weights (at normalized W=1 there is a uniform positive gap by compactness, although its sharp value is not determined here).

For an unweighted full board equality with the exact average is possible precisely when every n-subset occurs the same number of times. Thus a finite-column star cannot in general realize its nominal worst row tariff.

Proof of necessity of the first clause: if the minimum reaches its universal average bound, each positive-weight column must itself attain the sharp local expected tariff, since every column contributes a nonnegative deficit. At even m, the previous even-odd tariff is strictly smaller by the even decrement identity. Hence fewer positive specified rows cannot attain rho_(2n). The proved even equality condition then forces all weights equal within a column and a balanced sign count.

It remains to characterize constant summed cost over row permutations, with no assumption of uniformity of column totals.

## 1. The cost kernel spans every labeled Johnson direction

Let V be complex functions on n-subsets of [2n]. In the base row order, define

    c(S)=n-max_{0<=r<=2n}(2|S∩[r]|-r).

This is the unweighted edit count for that column. Let U_j be the span of incidence functions 1[J⊆S], |J|=j. Then U_0⊂...⊂U_n=V, since summing incidence over one extra point expresses every lower incidence. Define orthogonal invariant layers W_j=U_j⊖U_(j-1), taking U_(-1)=0.

For j=1,...,n choose the first j consecutive pairs (a_i,b_i)=(2i-1,2i) and set

    h_j(S)=prod_{i=1}^j (1[a_i∈S]-1[b_i∈S]).

This belongs to U_j by expansion and is orthogonal to U_(j-1): every incidence monomial of degree less than j omits some complete pair, whose transposition preserves that monomial and negates h_j. It is nonzero. Thus all n+1 layers are nonzero. The commuting algebra of S_(2n) on V has dimension n+1 because a commuting matrix is constant on ordered-pair orbits, classified by |S∩T|. Complete reducibility and this dimension imply the n+1 already found invariant layers are mutually inequivalent irreducibles (any further split or repetition would increase the dimension).

The decisive exact calculation is

    <c,h_j> = (-1)^j Cat_(n-j),        Cat_r = binom(2r,r)/(r+1).

Indeed h_j vanishes except when each paired slot contains exactly one selected site. An orientation + means an up/down pair, with a peak of 1; orientation - means down/up, with peak 0. Every pair returns to height zero. The remaining 2(n-j) slots form a balanced walk. If its maximum is >=1, c is independent of all pair orientations, and the alternating sum vanishes. If its maximum is zero, c equals n minus the indicator that at least one pair is oriented +. Its full alternating coefficient is (-1)^j. The remaining walks of maximum zero are precisely reflected Dyck paths, counted by Cat_(n-j). This is strictly nonzero at every j.

Thus c has a nonzero projection onto every nonconstant irreducible W_j (and a positive constant projection for n>=1). The span of its full relabeling orbit is V. In particular the span of all orbit differences is exactly the orthogonal complement of constants.

Let w(S) be the aggregate column total weight on each n-subset divided by W. The normalized total cost over a row permutation sigma is <w,sigma c>/(2n). It is constant in sigma iff w is orthogonal to the orbit differences, hence iff w is constant. This proves the theorem and its converse.

## 2. Quantitative incomplete-bank certificate

For already individually optimal even columns put M=binom(2n,n) and delta=w-1/M. Let X be total edit fraction under a uniform row order. The invariant-layer covariance identity (Schur orthogonality) yields

    Var(X) = (2n)^(-2) sum_{j>=1} ||delta_j||² ||c_j||² / dim W_j.

By the displayed Catalan pairing and Cauchy, ||c_j||² >= Cat_(n-j)^2 / [2^j binom(2(n-j),n-j)]. The latter denominator is exactly ||h_j||². Define
    gamma_n = min_{1<=j<=n} Cat_(n-j)^2 /
              [(2n)^2 2^j binom(2(n-j),n-j) dim W_j].
This is strictly positive. Explicitly dim W_j=binom(2n,j)-binom(2n,j-1); for this dimension formula one can use the standard up/down incidence recursion, or use the universal bound dim W_j<=M to avoid it. If the support of w has size b<M, then ||delta||²>=1/b-1/M. Since 0<=X<=1/2, Var(X)<= (1/2)(E X-min X) by expanding (X-min X)(1/2-X)>=0. Consequently the true minimum satisfies

    min X <= rho_(2n) - 2 gamma_n (1/b-1/M).

This explicit gap applies to banks of individually optimal even columns. Arbitrary partially missing/nonoptimal columns still have a strict gap by the equality characterization and compactness, but the formula above has not been established for them.

## 3. A reduced odd-row analogue

Let M=2n+1 and use only the reduced optimal per-shore weight profile from the odd theorem: n one-sites of weight a=1/(2n), n+1 zero-sites of weight b=1/(2(n+1)). On the n-subset module, its cost vector likewise has nonzero projection onto every W_j, j=1,...,n. Therefore equality for banks of these reduced columns requires and is attained by the full uniformly weighted n-subset orbit (or the complemented larger-one-set profile with a consistent convention). This last clause is for columns in a single common reduced orientation convention; mixing the complemented type need not use the same linear cost orbit. Arbitrary odd optimal weights have a nontrivial [equality polytope](https://github.com/eliottcassidy2000/math/commit/adb56d565e3000ea118b7c6fc06a0fe80e2c8cb4); the even uniqueness argument cannot simply be transplanted.

Proof of the odd cyclic-vector assertion: use the same h_j. Each pair now raises the walk by delta=a-b>0 regardless of orientation. A + pair has peak H_i=(i-1)delta+a, whereas a - pair has no peak above its two endpoints. Fix the residual walk and let M0 be the maximum when all j pairs are negative. The full maximum under an orientation choice is max(M0, {H_i: plus pairs}). Inclusion-exclusion shows its full jth alternating coefficient, up to a fixed nonzero sign, is (min_i H_i-M0)_+=(a-M0)_+. This follows by integrating the indicator that at least one chosen peak exceeds a test height. Its sign is the same for every residual walk; there is no cancellation. A residual with all its negative steps first and then all positives has M0=j delta<a (j<=n), giving a strictly positive contribution. Hence every nonconstant Johnson direction survives. Restricting all columns to the same reduced convention makes the previous orbit argument valid.

## Archive transfers

- [Collatz minimum-run Johnson transfer](https://github.com/eliottcassidy2000/math/blob/47664699f68762996941e5eea55dc0da993aaa98/05-knowledge/results/collatz_minimizer_local_histograms_lag_holonomy_20261210.md): use the nested incidence filtration; that trace on a prime cycle annihilates all but two modes, whereas the alternating paired Dyck test here shows every mode survives. A genuine distinction between mean and complete orbit.
- [Ferrers Hall-Smith Catalan ramp walk](https://github.com/eliottcassidy2000/math/blob/47664699f68762996941e5eea55dc0da993aaa98/05-knowledge/results/tournament_ferrers_hall_smith_catalan_and_ramp_walk_20261210.md): a physical micro-walk can expose an exact Catalan coefficient after forgetting a whole layer. Here the j paired zero-height ribs leave the residual reflected Dyck walk, giving the exact harmonic pairing.
- [Level-11 trefoil signed path switch metagraph](https://github.com/eliottcassidy2000/math/blob/47664699f68762996941e5eea55dc0da993aaa98/05-knowledge/results/level11_trefoil_spanning_switch_metagraph_20261205/README.md): adjacent swaps preserve a named transported seam, while a four-node quotient cannot replace the joint response. Here the local adjacent pair orientations are the signed test for a whole irreducible module, and equality of the scalar tariff forces the full labeled bank.

The theorem forces a combinatorial size constraint for saturating the sharp weighted star bound, and identifies the exact parity/symmetry reason. The remaining task is quantify the optimum at restricted column counts or exploit such strict cost in the global clique-transversal graph; neither follows automatically from the local tariff.