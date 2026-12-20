# Closed folded ranks at every dyadic dual cap

The [last-five-gate calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ff226c93cd1cbedf698fe0689919086e8a9f8065/research/euler-project11-folded-final-five-gates.md) uses small circular intervals in the missing-face dual. At **every dyadic threshold of the dual**, that complex is exactly a nerve of evenly spaced circular arcs. Its known equivariant homology gives closed ranks (including the critical clocks), without enumerating faces. This extends the endgame calculation to a sparse sequence of checkpoints across the entire folded filtration, not to every intermediate cap.

## The degree slices and the arc nerves

Take a folded pure circle of n positions, with odd residual rotation order u, d=n/u, and write L=2^n−1. For 2≤p≤n, set

    k=n−p,       T_p=2(L−2^(k+1)).

The Alexander dual at folded cap T_p consists of masks whose smallest rotated binary value is <2^(k+1): precisely the faces contained in a cyclic interval of k+1 successive positions. It is the complex N(n,k) of [Adamaszek, Adams, Frick, Peterson and Previte-Johnson, Nerve complexes of circular arcs](https://arxiv.org/abs/1410.4336). For the original, pre-fold degree multiply T_p by the [fold rescaling factor](https://github.com/eliottcassidy2000/absolute-shtuka/blob/07b29dacf92b64f5ac0fd212802ec7a562cdebf2/research/euler-project11-dyadic-fold-exact-degree-rescaling.md). Chronological order of these folded caps is increasing p.

Let m=floor(n/p). The invariant reduced homology of the primal downset is concentrated in one indicated degree (with no homology if its dimension is zero):

| Condition | Primal homology degree | Dimension B_p |
|---|---:|---:|
| p does not divide n | n−2m−2 | 1 |
| p divides n | n−2m−1 | gcd(p,d)−1 |

Indeed the cited Theorem 3.6 gives an odd sphere in the noncritical case and a wedge of p−1 even spheres in the critical case. In the noncritical case the one-dimensional binary homology is fixed. At a critical cap the rotation permutes p named generators with exactly one relation, their sum (Propositions 6.1 and 7.2 of the same paper). The shift by d has gcd(p,d) orbits on those generators. Taking invariants is exact since u is odd, so subtract the one invariant relation. Equivariant Alexander duality over F₂ shifts the indicated degree. The resulting binary cohomology has the same invariant dimension as homology because the subgroup has odd order.

## Transfer trace for the chain count

Let A_p be the (p−1)-state zero-run matrix: the states are 0,…,p−2, every state can read a 1 and return to 0, and state j can read a 0 and go to j+1 if j+1≤p−2. Then the invariant chain dimension and complement rank are exactly

    C_p = (1/u) Σ_(j=0)^(u−1) tr(A_p^gcd(n,dj)),
    rank_p = (C_p−B_p)/2.

To see the trace formula, complement the face to count the cyclic bit masks excluded from N(n,k). These are the cyclic words that have no run of p−1 zeros. A nonempty mask fits in k+1 positions exactly when its complement contains a run of at least p−1 zeros; the all-zero word is admitted to the nerve and excluded from the trace. Each fixed mask under rotation by dj is a repeated word of length gcd(n,dj); its admissibility is read on the periodic repetition, so the same cyclic automaton trace applies even to short periods. Each accepted periodic word has exactly one run-state lift, because it contains a 1 resetting the state. Burnside gives C_p. The [odd-clock chain conjugacy](https://github.com/eliottcassidy2000/math/blob/fa3eb33add616103d627fef9310989f9f06fffb9/research/project11-hyperbola-complement-filtered-simplicial-homology.md) gives the rank formula from C_p and B_p.

As a concrete clock distinction, take n=12, d=4 (order three). At p=4 the critical dual wedge gives three invariant classes in primal degree 5. At p=5 it gives one class in primal degree 6. At p=n the dual consists of isolated vertices and the formula returns precisely d−1 penultimate classes, matching the previously computed final gate. The same circle can therefore have several distinct homology degrees under discrete dyadic caps; it is not always a graph cycle or a tetrahedral boundary. I checked the rank and chain formulas directly at all 86 such caps for n=3,…,10 and odd residual clocks.

The identification transports a known topological theorem to the finite Witt comparison and gives explicit marked ranks. The cutoff intervals between dyadic slices, nonlinear retractions, and integral descent are separate questions.
