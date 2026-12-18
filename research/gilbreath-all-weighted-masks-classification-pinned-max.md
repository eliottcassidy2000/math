# All universally commuting weighted Gilbreath block masks are equal-height Pascal masks

**Theorem.** Let w be a nonzero block of length L with arbitrary nonnegative **real** heights. Let V_w replace each input height a by the block a w. Then D^L V_w=V_w D on every nonnegative input tape if and only if L is dyadic and w is a positive scalar multiple of a shifted binary Pascal row. In particular neither irrational heights nor unequal integer heights add any universal masks.

This completes the weighted problem from the [finite height bank](https://github.com/eliottcassidy2000/math/commit/e54ddf85f2786a12e3a00a5013b6760bfe1a6038), using the [all-depth binary theorem](https://github.com/eliottcassidy2000/math/blob/68f722d8f72865c09da8369b1906584f1a838f9e/research/gilbreath-exact-dyadic-mask-pascal-retraction-all-depths.md) and the zero-insertion sufficiency already proved in the [Pascal-pulse note](https://github.com/eliottcassidy2000/math/commit/835a1fe8f0cbf8e13b7bf24437a9b5024cc07f8d).

## 1. One named boundary reads exactly one pulse

Use backward differences U at columns y, giving forward depth-L output at y=L+j. Let s be the first occupied address and A=w_s>0. Extend the first block periodically to the left at scalar a, and the second periodically rightwards at scalar b. The dividing column is L+s, since the intervening s entries are zero. For the unscaled periodic block write q_t for the height at the column immediately left of the dividing column after t backward steps (0≤t<L). At the dividing column, no right-hand information can enter the backward updates. For a=1, its starting height bA therefore evolves by the scalar maps x -> |x−q_t|, in order.

Universal commutation implies that the final value is A|1−b| for every b≥0. Choose bA larger than sum q_t and A. Each step then subtracts q_t, so the equality proves **sum q_t=A**. At b=0 the scalar iterates are bounded above by max q_t, yet the final value is A. Consequently **precisely one q_t is nonzero, and it is A**. This part is not a claim that a short bounded set of height ratios suffices universally.

## 2. The maximum principle forces all heights into one lattice unit

First, the equal-input case (1,1) says the periodic row is identically zero at time L. The full time column immediately left of the cut (including time L) has every entry in A Z. If this holds for a column u, it also holds for its predecessor: the predecessor's entry at time t satisfies
```text
|h_t(u−1) − h_t(u)| = h_(t+1)(u)
```
and the predecessor's entry at time L is zero. Both possible signs give multiples of A, so repeat around the period. In particular **every initial weight is a nonnegative integer multiple of A**. No integrality of the original mask was assumed.

Now run the actual input pair (3,1) and keep the same cut. The dividing cell starts at A; its only nonzero left neighbor through the whole calculation is 3A once. It stays at A or 2A throughout. If M=max w, all columns on or right of the cut are consequently bounded by max(M,2A): it holds initially, the cut was just checked, and an absolute difference of two nonnegative values at most this bound also satisfies it. The output is 2w and its maximum 2M lies in this right-hand region. Therefore 2M≤max(M,2A), or more precisely the maximum of the two possible bounds M and 2A cannot reach 2M if M>A. So **M=A**. Together with the lattice result, w=A times a binary mask.

## 3. Finish the classification and a finite test

Now divide by A. The normalized nonzero binary mask is untouched by reduction modulo two. On an isolated-block input the linearized identity is
```text
(1+X)^L W(X) = (1+X^L) W(X).
```
Cancellation over F₂[X] forces L to be a power of two. At such L the (3,1) retraction theorem forces W(X)=X^s(1+X)^r. The archived dyadic zero-insertion argument gives sufficiency for all input tapes.

A height-dependent certificate follows immediately. It suffices to test **(1,0), (1,1), (3,1), and (1,B)** for any integer B with B A > max(A, 2^L M). The crude 2^L M can be improved to L M: on the unscaled periodic tape the supremum never increases, so sum q_t ≤ L M. Thus one can take B=floor(L M/A)+1 when L≥1. These four tests imply the one-pulse and lattice/max arguments above. After binary normalization the isolated-pulse test forces dyadic length and the already-included (3,1) test forces the exact Pascal mask. Conversely any valid mask passes the four tests. This replaces the entire Farey bank with four tests, whose last height can depend on the particular mask.

The ingredients are the [ordered-deck phase](https://github.com/eliottcassidy2000/abstract-structures/blob/75d6a673fcd22d55d1a090eff1eed7fba3497131/abstract-concepts/gilbreath-ordered-gap-deck-exact-pascal-observer.md), a [fixed named boundary](https://github.com/eliottcassidy2000/math/blob/68f722d8f72865c09da8369b1906584f1a838f9e/research/gilbreath-exact-dyadic-mask-pascal-retraction-all-depths.md), and a two-sided read in the same spirit as the [marked Petersen comparison](https://github.com/eliottcassidy2000/math/commit/938d6e7f420afaf8b072d0ab77801532c83df73b). This closes the fixed-mask classification, not Gilbreath's prime-gap conjecture.
