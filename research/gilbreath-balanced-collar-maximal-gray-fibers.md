# Exact Gray addresses and a sharp wheel scale for balanced collar fibers

This extends [Littlewood's two-sided unsigned first-hit collision](https://github.com/eliottcassidy2000/math/blob/79457a8e495bfc181aeced1be73c3433836b85fd/research/littlewood-gilbreath-balanced-collar-first-hit-sharp-span.md) by giving a compact dyadic realization of the [concurrent sharp exponential fiber](https://github.com/eliottcassidy2000/abstract-structures/blob/36abca0bcf531b30700657a0ffa827a1eb2511f9/abstract-concepts/gilbreath-balanced-unsigned-collar-sharp-exponential-fiber.md), with exact Gray sidecar and minimal wheel scale for that realization. The model is a finite positive integer half-gap tape. Fix the first and last r raw gaps via the signed ordinary edge jets, their total span, both next unsigned depths r, and the exact old apex. The shortest length leaving a balanced unknown pair is 2r+2. At that length a report leaves **at most 2^r possible tapes**. This is attained at every r, even at any prescribed common wheel and residue precision. Moreover, the attaining fiber's hidden addresses are an exact reflected Gray code.

## Bound and construction

The span leaves only the left hidden value x free, since the right hidden value is S−x for a known S. If the left collar has right-edge diagonal a_0,...,a_(r−1), its depth-r reading on adjoining x is obtained by running the r maps z↦|z−a_j| in increasing j. A single absolute-value fold has at most two preimages, so one next unsigned read bounds the joint fiber by 2^r.

For equality, take the left raw collar
```
L = (2,4,...,2^r),    S = 2^(r+1),
T_x = (L, x, S−x, reverse(L))    for odd x in (0,S).
```
The collar diagonal is (2^r,2^(r−1),...,2). Each successive fold maps the odd points in its interval onto the odd points in the lower half, exactly two to one. In particular both readings equal 1. The first absolute-difference row is palindromic: the three center entries are d,2d,d with d=|x−2^r|, and the outer differences mirror. Every later row stays palindromic, so the apex is 0. The span is 6·2^r−4, independent of x.

Scaling by a common multiple of the desired ordered modulus and the exact wheel scale below gives admissibility and shared residues. This does not realize the tapes on actual consecutive primes.

## Exact common wheel of the dyadic fiber

Let N=2^r. A positive integer scale Q makes the **whole aligned union** admissible if and only if Q is divisible by the primorial through N, and additionally by 5 for r=2 or by 11 for r=3. This is sharp for this construction, not a lower bound over all catalogs of maximizers.

The union consists of the fixed offsets 2^(j+1)−2 and their reflections in span 6N−4 (j=0,…,r), plus the N consecutive odd offsets 2N−1,2N+1,…,4N−3. It fills mod 2, and the middle progression fills every odd prime p≤N. Scaling by a unit preserves a full residue set, while scaling by p collapses it to one class. The union has N+2r+2 elements so no prime above that can be filled.

For a fringe prime p=N+d with 1≤d≤2r+2, apply the affine map u↦(u−(2N−1))/2 mod p. The central residues become 0,…,N−1. The reflected fixed offsets are reflected in N−1 in this coordinate; thus it suffices to check the left fixed offsets. Their new residues are represented by
```
2^j − (N−d+1)/2,  j=0,…,r.
```
For r≥7 the inequality N/4>(3d−1)/2 holds. The entries at j=r−1,r are already in [0,N−1]. For j≤r−2 the entries are negative and moving them forward by p also puts them in [0,N−1], by that inequality. So none fills a missing class. The replay checks all fringe primes for r=1,…,6, giving only p=5 at r=2 and p=11 at r=3.

## Exact sidecar and target distinction

Let i=(x−1)/2 and write its r most significant-to-least index bits as b_0,...,b_(r−1), padded to length r. Record the comparison at each left seam fold, using 0 below the pivot and 1 above. The first sign is b_0. For j≥1 it is 1 XOR b_(j−1) XOR b_j. Indeed the lower half reverses the rank of the next odd input (bitwise-complementing its suffix); the upper half preserves the rank. Induction gives the formula. Consecutive x in the fiber change exactly one of these signs, and all 2^r sign words appear. The right-side seam signs duplicate the left ones after the first fold, and the first right sign is its complement. Thus r bits are necessary and sufficient to reconstruct the hidden pair, with this specific collection of r physical signs attaining the bound. Dropping s of those signs leaves exactly 2^s candidates, even if every retained sign is also read from the other side.

Without scaling, pinning the whole gap word mod 2^s, for integer 1≤s≤r+1, fixes exactly the bottom s−1 binary index bits on this example. The bound on a nonempty fiber becomes 2^(r−s+1) here, and the first r−s+1 left seam signs recover it. Scaling is the separate operation that restores the full ambiguity at arbitrary moduli.

This is a reconstruction budget, not a claim that r bits are necessary to answer the first-zero question alone. For r=2 the four members have first-zero depths 5,3,3,5 in increasing x order. For r=3 all eight members have first zero only at the apex. In particular a large raw fiber need not conceal any first-zero uncertainty. The first-zero and exact-regeneration targets cannot be interchanged.
