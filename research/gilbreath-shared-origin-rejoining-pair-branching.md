# Shared-origin Pascal branching by endpoint-neutral pairs

Heraclitus's [shared omission tree](https://github.com/eliottcassidy2000/math/blob/0dcbcc7c1bf254395a9c90eb839364b59093dddb/research/heraclitus_gilbreath_fixed_limit_shared_prime_omission_tree.md) branches sparsely so that the union of occupied addresses stays small. The construction below branches in every pair of blocks, with polynomially many children per pair, while the number of physical addresses still stays polynomial. The children rejoin at the same integer endpoint, not just at the same wheel residue.

**Theorem.** Fix an extendible ratio C,K with rad(K)|C, a legal initial prefix in the width-b full/alternating model, an arbitrary prescribed future mask itinerary, and a normalized limit L strictly above the minimum for that itinerary. For every fixed positive integer r there is a family of synthetic trains with that prefix, itinerary, and exact limit L such that:

- their entire union of offsets omits one common residue at each prime;
- at each sufficiently late pair beginning at block j, there are at least j^r distinct choices, independently of the previous pairs;
- every sufficiently late mark satisfies L·2^j−D_j=O(j^B) for a fixed B depending on b and r;
- at depth n there are at least exp((r/2)n log n−O(n)) distinct prefixes, but their union has only O(n^(r+1)) physical addresses.

This is a statement about an admissible union, not simultaneous or individual consecutive-prime realizations.

## The balanced perturbation

Use the [arbitrary-itinerary continuation theorem](https://github.com/eliottcassidy2000/math/blob/e294f430ba457810a8a1a991fecf077ca5259156/research/gilbreath-infinite-extension-any-prescribed-full-alternating-schedule.md). A full block of mark E has displacement bE. An alternating block has displacement (b/2)(E+C). For the next pair let w_1,w_2 be the coefficients of their marks, each either b or b/2, and g=gcd(w_1,w_2). Find baseline marks E_1,E_2 from the common endpoint x. For each admissible perturbation δ replace them by
```
E_1 + (w_2/g)δ,     E_2 − (w_1/g)δ .
```
The total displacement is independent of δ. Intermediate addresses, including the seam between blocks, are affine in δ and there are at most 2b distinct addresses to check for one option. The next pair has exactly one starting endpoint for all prior histories. The previous mark may still be different, which is why all comparisons below are checked across the whole height band rather than only along each baseline.

## One common avoidance bank

When preparing the pair beginning at j, activate all primes up to a monotonically increasing cutoff z_j=O(j^(r+1)) chosen larger than the maximum allowed total number of positions, including the new pair's at most 2b·j^r positions. Every newly activated prime exceeds the old union size by the precedent cutoff, so choose one omitted residue in that old union. Never reset an omission once activated. Keep every old omission.

For the baseline marks, follow the small-wheel stationary prescriptions: on p≤b+1 full blocks are parked at x, and alternating blocks traverse only x,x−C, both already present at the relevant seam modulo p. The invariant follows because an alternating block ends with C and a legal full block on such a wheel cannot move. At large primes the progression restrictions exclude at most b classes for each mark; primes dividing the scale see only zero gaps. The same CRT and fundamental-lemma argument as in the arbitrary-itinerary theorem picks each baseline mark in any interval of length z_j^A times a fixed constant, simultaneously for all the fixed omissions. This use of a larger cutoff is valid without any relation to just one branch's size.

Now take δ in multiples of K times the product of primes through 2b. This preserves the scale lattice and all small-wheel prescriptions. At primes dividing that progression step the perturbation is zero. At any remaining active prime, each of the at most 2b new addresses excludes at most one progression class for δ. If the linear coefficient vanishes it excludes none, since δ=0 describes the safe baseline. Also all such primes exceed 2b. Apply the same interval sieve now with dimension 2b. Every interval of length O(z_j^A') in δ, for a fixed A', contains a legal perturbation. All these choices preserve the same r_p, so we can use j^r of them together, not separately for each prime or each path. Disjoint intervals inside a polynomial δ-window provide the choices. At all primes above the cutoff, admissibility holds by cardinality at this stage. Persistence of the witnesses then proves admissibility for the union of the entire infinite tree.

## Keeping the limit and the hits

Set R_j=j^B with B large enough to dominate every sieve interval and the combined window needed for the j^r perturbations. Require marks in
```
[L·2^j − (5/4)R_j, L·2^j − R_j].
```
Pick baselines in the middle half of the band and choose positive perturbations at most min(R_j,R_(j+1))/32. The coefficients in the pair adjustment are at most two. Thus both perturbed marks remain in the prescribed bands. Since R_(j+1)/R_j→1, the bottom of the next band is strictly above twice the top of the previous band for all large j. Every local hit therefore holds on every combination of consecutive choices, including transitions between gadgets. To start, take a sufficiently long prefix of a minimizing train of the same itinerary; because L is strictly above its limiting value, the first new band lies wholly above twice its last mark. All marks then converge to the chosen normalized limit.

The union adds at most 2b·j^r positions for each pair, rather than multiplying the previous address count. Different choices have different first marks, so the lower bound on distinct prefixes multiplies the j^r options over disjoint pairs. This proves both the entropy lower bound and the polynomial size of the physical register.

## Archive checks

The [finite two-child common-origin test](https://github.com/eliottcassidy2000/math/blob/0d92ccb654518d444c3445776ccceb10fd2553dc/research/gilbreath-third-mask-two-possible-continuations-shared-origin.md) and [common-wheel switch cubes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-wheel-switch-cubes-and-three-way-sieve-coupling.md) distinguish pooled legality from per-corner legality. The [late-carry atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-dyadic-many-block-late-carry.md) cautions that common endpoint does not imply common nonlinear trace; no such identification is used. [Erased switches and joint moments](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erased-switch-joint-prime-wheel-moments.md) distinguish counting on one shared residue assignment from multiplying marginal probabilities. Our product counts paths because of integer rejoining and uniformly safe comparisons, not because the wheel restrictions factor over branches.
