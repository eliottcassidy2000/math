# A four-state transfer counts every local batch repair distance

The [fixed-port batch diameter](https://github.com/eliottcassidy2000/math/blob/a3fed895a093302a7bb1fe0527640bccaff7250c/research/tournament-31-prescribed-port-exact-fixed-gap-batch-diameter.md) gives the extreme cost for prescribed matching size k. One can also compute its full histogram for arbitrary fixed gaps without listing their port sets.

For each path, assign each edge a state S contained in {1,2}, recording which of the two matchings contains it. Consecutive states R,S are permitted exactly when R∩S is empty. Give S weight x^[1∈S] y^[2∈S] z^[S={1}]. Initialize with state empty and weight one, traverse each path edge with the transfer

    v'_S = x^[1∈S] y^[2∈S] z^[S={1}] Σ_(R∩S=∅) v_R.

At the end of each gap sum over the four states and multiply the resulting polynomials over gaps. Then [x^k y^k z^r] is the exact number of **ordered** pairs of feasible incoming port sets at r replacements. Matchings and their unmatched port sets determine one another on paths, so the transfer does not count alternate repair sequences. The exponent of z counts old edges removed, not twice that count.

## At maximum capacity there is a closed product

When k is maximum, each even gap is frozen in its unique perfect matching. In an odd gap of 2b+1 vertices there is one port, at any of b+1 alternating positions. Moving it by 2r positions costs r, so its ordered-pair distance polynomial is

    (b+1) + 2 Σ_(r=1)^b (b+1−r) z^r.

Multiply these polynomials across the odd gaps. In particular a single pair of uniformly chosen feasible port sets at maximum capacity has expected replacement cost Σ b(b+2)/(3(b+1)), summing over the odd gaps. This follows by dividing each first moment by (b+1)^2. It distinguishes a few long odd gaps from many short ones even when the two profiles have the same diameter.

Both statements concern fixed progressions and local decoder feasibility. Port pairs must still be obtained from compatible physical triangles to apply this histogram to a three-clock completion.
