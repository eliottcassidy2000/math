# The complete Gilbreath response has a Pascal gate syndrome mod four

The [all-precision gate-chain rule](https://github.com/eliottcassidy2000/math/blob/67ff52470dd860d5fb887764d829d7685113dc98/research/weil-gilbreath-one-site-all-precision-gate-chains.md) describes the signed coefficient at one moved prime within a comparison chamber. Collect **all** source coefficients at once, before multiplying by the physical edit size. For the formal height-n board (including the initial ordinary difference, whose signs are fixed positive), the first correction lives in a vector space of dimension exactly **n−1**, even though a potentially much larger set of gates contributes. An explicit left-boundary register synthesizes every first correction. Among individually visible gates, one or two flipped signs can never hide from the full vector; at height n≥3, three can.

This concerns formal sign boards and the signed integer linear response, not the nonlinear apex across chambers, nor independent choices of prime-window signs.

## The exact syndrome

Let D=z−1, where z shifts the top prime coordinates by one site. The all-positive formal response polynomial is D^n. Let C(z) be the signed response for a given gate board, with input coordinates p_j/2. Modulo 4 only singleton negative-fold chains can contribute to C−D^n. A negative gate at output height h≥2 and position i contributes

    C(z)−D^n ≡ −2 (−1)^(n−h−i) binom(n−h,i) z^i D^h    (mod 4)

when considered alone; the sum of these contributions gives the full result. The bottom response of the gate is z^i D^h and its remaining signed Pascal coefficient is the displayed prefactor. Call a gate visible if binom(n−h,i) is odd. Therefore over F₂ the syndrome is

    (C−D^n)/2 mod 2 = Σ_(visible negative (h,i)) z^i (z+1)^h.

Writing w=z+1, each visible gate contributes w^h(1+w)^i. All these polynomials lie in span(w²,…,w^n) because i≤n−h. Every gate (h,0) is visible and gives exactly w^h; hence rank n−1 and the left-boundary marks synthesize every syndrome uniquely. A gate at (h,i) can be replaced in the first-response syndrome by flips on the left boundary at heights h+s where s is a binary submask of i. This replacement does not preserve the higher gate-chain terms in general.

For a simultaneous physical edit p_j↦p_j+4t_j staying in a chamber, the displacement is 2 C(t) (coefficient pairing), so the syndrome is the first new information for the displacement mod 8 beyond the positive-board response.

## The smallest invisible change among visible gates

Each visible gate is nonzero. Two distinct visible gates cannot cancel, because the orders of vanishing at z=0 and z=1 of z^i(z+1)^h recover i and h separately. Three can cancel: choose any h with 2≤h<n and with m=n−h odd. Then (h,0),(h,1),(h+1,0) are all visible and their sum is

    w^h + z w^h + w^(h+1) = 0.

Take h=n−1 to see the three-gate relation for every n≥3. For that topmost triple the integer functional actually agrees with the positive board: the final gate negates an entire difference whose two inputs were both negated. To see a **genuine** hidden second correction, take n≥5 and h=n−3, with the same pattern. A concrete n=5 example is negative gates (2,0),(2,1),(3,0). The output polynomial over the integers is

    D^5 − 4 z D²,

so the syndrome is zero while the mod-8 coefficient vector differs. To check, at height 2 both values at i=0,1 are negated. At height 3 the sign at i=0 compensates both parent signs, restoring that output exactly. The height-3 output at i=1 retains an extra +2 z D². All remaining signs are positive; the i=1 entry at height 3 reaches the height-5 apex with coefficient −2. Thus the extra polynomial is −4zD². This formal witness distinguishes the compressed first register from the second gate-chain information demanded by mod 16 physical edits.
