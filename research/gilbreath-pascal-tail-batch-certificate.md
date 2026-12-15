# A certified Gilbreath tail pays for a batch of future gaps

[Littlewood's one-apex sidecar](https://github.com/eliottcassidy2000/math/blob/abf5995977246b1645cab560085d8e4811aa43a3/research/gilbreath-packed-right-edge-midpoint-two-million.md) retains a certified binary tail and its number of ones. The same count can certify a whole next block without computing its absolute-difference rows. The sufficient budget grows at dyadic batch size T as T^(log₂3), not exponentially in T. This is a bounded-block theorem, not a uniform bound on future prime gaps or a proof of Gilbreath.

Use half-units for the even interior of an actual right-edge row, starting with an apex already known to be 1. Assume all current half-entries and the next T input half-gaps are at most H≥1. This bound propagates by absolute differences. Fix a previously certified binary suffix starting at m₀ and let W be its number of ones. Set d_s=2^popcount(s). It suffices for all the next T actual apices to be 1 that

    W > (H−1) d_(T−1) + (H+2) Σ_(0≤s<T−1) d_s.

At T=2^h the threshold on the right is (H+2)3^h−3·2^h. The result applies to arbitrary even-gap tapes having the same initial apex and carries, not just to prime gaps. The arithmetic use is to supply a genuine future gap ceiling.

## The masked shift identity

Let b_s(j) be the parity of the even half-entry at depth j on row s (using index zero at the shallow end). When row s is advanced, and while its apex stays one, each even interior half-entry of the next row is the previous even carry before its fold against the old center at the same depth. Thus

    b_s(j) = b_(s+1)(j) XOR b_(s+1)(j+1)

at every old interior depth, including the old last even position. In fact the identity uses only the even interior recurrence.

If row s has ≥H ones in its certified binary suffix, advance the cutoff from m_s to m_(s+1), just past the H-th one of that suffix. The incoming new carry is at most H; folding against binary centers leaves it unchanged on a 0 and decrements it on a 1 until binary. Hence it is binary at the new cutoff and remains binary through the new last even entry. That entry folds with the previous apex 1 to give a new apex 1.

Mask each row parity to its binary suffix starting at its own cutoff and extend by zero elsewhere, obtaining a finitely supported function B_s on integer depth. Use Δ=I+shift with (shift f)(j)=f(j+1). The defect D_s=B_s+ΔB_(s+1) is supported on the scanned old belt, except possibly one point at the far right. Inside that belt it equals the old bit except at the very last position, where the first newly retained bit may toggle it. At depths smaller than m_s both terms are zero because the cutoff advances by at least one. At depths beyond the old last even entry only the one new terminal position can contribute. Therefore ||D_s||₁≤H+2. This accounts for both boundaries; simply throwing away the scanned belt without those corrections is not valid.

Over F₂, Δ^s has exactly d_s terms by Lucas (or (I+shift)^(2^i)=I+shift^(2^i)). Inductively substitute B_i=ΔB_(i+1)+D_i:

    B_0 = Δ^s B_s + Σ_(0≤i<s) Δ^i D_i,
    W ≤ d_s ||B_s||₁ + (H+2) Σ_(0≤i<s) d_i.

Thus row s still has at least H ones whenever W exceeds the corresponding threshold. This proves successive advancement with no assumption that these parity bits are independent. The threshold increases in s: successive difference is (H−1)d_(s+1)+3d_s>0. Hence only the last pre-append threshold needs testing. Taking one additional threshold (s=T) also guarantees enough ones to cool the odd midpoint on the final edge; at all intermediate steps the failed-to-cool midpoint obstruction is already ruled out because an odd midpoint state entered from centers ≤H is at most H in half units and the binary tail has ≥H ones.

## Small actual-prime examples

The table is obtained by rolling the true prefix once to each listed prime, then certifying from its stored suffix and only the maximum half-gap in the next block. No frequencies from the interior of the future difference rows are inputs to the bound. Direct rolling additionally agreed at all listed endpoints.

    start P    W     future H     T    threshold   end P
     8167     498       10       11      432       8263
    17881    1002        9       15      691      17989
    22343    1191       18       14     1116      22483

Proof inputs and scope are distinct from the [adaptive Pascal verifier](https://github.com/eliottcassidy2000/math/blob/6211775453d8a878891a846424aa9c9e630dcc1b/research/gilbreath-adaptive-pascal-barrier-through-fifty-million.md), which reopens individual integer entries; this bound can skip a block for the apex query, but does not return the next integer edge for free. A uniform prime proof still has to produce growing marked suffix mass (or a substitute) often enough and in good enough relation to future maximum gaps. Equality in the triangular array is not inferred from the parity alone.
