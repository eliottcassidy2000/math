# The dyadic Pascal reserve at fixed original tail weight

The [dyadic parity-block law](https://github.com/eliottcassidy2000/math/blob/8c4d6430a484dd69a17f6076cb296598acbee531/research/gilbreath-pascal-reserve-full-law-at-dyadic-codimension.md) assumes uniform fair targets for its distribution, while its distance formula is deterministic. Here is an exact null model conditioned on the **original** number of ones, even when the decoder has already XOR-folded the target. It is the reserve analogue of the earlier [fixed-middle-weight Pascal comparison](https://github.com/eliottcassidy2000/math/blob/62f7606b16c92e1f109418fc71d563c791edbbab/research/gilbreath-ragged-pascal-fixed-middle-weight-enumerator.md). It does not assume the location of ones on an actual prime-generated tape is uniform.

Retain the notation of the parity-block law: r independent parity constraints on blocks of g address classes, each class containing h folded bits. Suppose f original bits XOR to each folded bit; the original width is f h g r. High-bit folds have disjoint equal fibers and preserve the distance by the [deterministic fold recursion](https://github.com/eliottcassidy2000/abstract-structures/blob/2b2e0ac88d191b32c1ecf77a65958ff4d9e503bc/research/gilbreath-pascal-reserve-exact-dyadic-covering-radius.md). Use y to record original weight and z to record distance.

Let E_f(y) and O_f(y) be the even and odd parts of (1+y)^f. One class with w folded ones contributes

    B_w(y) = binom(h,w) E_f(y)^(h−w) O_f(y)^w.

Put b_w=min(w,h−w), a_w=|h−2w|, and choose the sign σ_w=+1 if w<h/2 and −1 if w>h/2. Ties need no sign below. Define

    U(y,z) = Σ_w B_w(y) z^b_w
    H_j(y,z) = Σ_(w:a_w≥j) B_w(y) z^b_w
    S_j(y,z) = Σ_(w:a_w≥j) σ_w B_w(y) z^b_w       (j≥1)
    J_j(y,z) = [H_j(y,z)^g − S_j(y,z)^g]/2.

For one block the full joint enumerator is

    A(y,z) = U(y,z)^g + Σ_(j=1)^h (z^j−1)[J_j(y,z)−J_(j+1)(y,z)].

For all blocks the answer is A(y,z)^r. In the unconstrained case r=0 in the parity-law notation, use U(y,z) to the power equal to the number of address classes instead. For an original weight W, extract [y^W] and divide the distance coefficients by binom(fhgr,W) (or by the actual original-width binomial in the unconstrained case).

## Why a signed polynomial is needed

The baseline cost is the sum of unconstrained majority costs. The block pays extra if every margin is nonzero, the strict majority bits XOR to one, and the cheapest reversal has exactly that margin. H_j^g counts all blocks whose margins are at least j; S_j^g weights them by majority parity. Their half-difference counts only odd blocks, and subtracting j+1 fixes the minimum. Ties never get an extra charge. The coefficient of y^W is taken after multiplying blocks, so their dependence at fixed total weight is retained. On setting y=1, E_f=O_f, the sign sum vanishes, and the published fair-bit formula returns. At a specified W, replacing odd parity by an independent fair coin is incorrect.

There is also a simpler explicit slice for h=2, r=1, f=1. With g pairs, let b be the number whose bits differ. For b>0, the distance is b and the number of inputs of weight W is

    2^b binom(g,b) binom(g−b,(W−b)/2),

interpreting the last binomial as zero for a nonintegral or out-of-range lower argument. If b=0, there are binom(g,W/2) inputs and all have distance 0 for even W/2 and 2 for odd W/2. This is the reserve counterpart of keeping the weights of two folded halves separately.

## Exact examples

* At width 8 and horizon 3, all 28 weight-two tails have distance two. For weight four the counts at distances 0,2,4 are 6,48,16. Thus the top reserve occurs for 16 of 70 weight-four tapes, versus 16 of 256 unconditional fair tapes.
* At original width 16 and horizon 11, one XOR fold gives width 8 and horizon 3. Among the 120 original weight-two tails, eight have distance zero and 112 have distance two. Those eight put both ones into the same XOR fiber. Conditioning on folded weight two instead would delete them.
* At original width 16 and horizon 11, weight eight gives counts 902,10432,1536 at distances 0,2,4. A full target census with folded decoding and independent direct Pascal-code comparisons verified these rows. The unconditioned width-8 census remains 8,64,104,64,16, so the fixed-weight split is additional data.

## Archive transfers

1. [Marked binary matrix halves](https://github.com/eliottcassidy2000/math/commit/6d65d97821f7ddb5db7af8a7a290b295cbd0e5bd): folding with the common address retained is exact for the target code, but identifying or forgetting the halves loses original mark information.
2. [Height-volume envelope](https://github.com/eliottcassidy2000/math/commit/945edceb0242d9b363fe5ba27d2b7a56fea62cf6): extremal output and number of inputs in a slice are different. The fixed-weight coefficient measures a slice, not just its maximum.
3. [Pollock local densities](https://github.com/eliottcassidy2000/math/commit/a2195afef8d952724e9aca95c241e797c17dd0c9): multiply disjoint local data before imposing the shared global constraint. Here coefficient extraction imposes total weight exactly; neither the local fair law nor a fixed global weight models the remaining prime order or the moving-seam cap.
