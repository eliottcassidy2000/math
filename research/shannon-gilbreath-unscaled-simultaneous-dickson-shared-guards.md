# Unscaled simultaneous prime-block forcing, with shared guard primes

This sharpens Weil's conditional realization after the [seven-switch Gilbreath trade](https://github.com/eliottcassidy2000/math/blob/db8a8fb93ba79b318972996d27b1647d70092a85/research/euclid-gilbreath-seven-switch-marginal-obstruction.md). Dickson's conjecture is the only unproved ingredient. In particular the forcing is for the original gaps, not an odd dilation, and the guard count is independent of how many windows are packed.

Let A_i ⊂ [0,D_i] be a finite list of admissible sets of desired prime offsets, each containing both endpoints, all offsets even. Thus A_i omits a residue modulo every prime. Assume sets nonempty and let N=Σ_i |A_i|, D=max_i D_i, and B be the maximum over windows of the number of undesired even positions in the interval. Under Dickson, all the A_i occur *simultaneously* as consecutive-prime blocks in disjoint windows of a single translated layout. At most B fresh guard primes suffice, each larger than max(N,D). The offsets and hence the original Gilbreath apex values are unchanged.

## Shared-phase construction

1. Use a common variable t, but give each window its own fixed translation c_i. For every small prime p≤N choose a missing class r_(i,p) of A_i mod p, and impose c_i≡−r_(i,p) mod p. Thus all desired sites in every window jointly avoid residue 0. For p=2 this imposes even translations.
2. Enumerate the undesired even offsets in each window. Choose B distinct primes q_j>max(D,N). At the j-th undesired even offset b_(i,j) require c_i≡−b_(i,j) mod q_j. Since q_j>D, no desired offset in that window is then hit. If there is no j-th offset in a window, choose any residue of c_i avoiding all desired offsets. This reuses one guard prime on at most one site per window, across as many windows as desired.
3. CRT gives each c_i modulo the same product M of small and guard primes. Choose representatives in order, spaced more than D apart. Later additions of multiples of M can put the windows in any requested order and make the gaps between windows arbitrarily large.
4. Set t=Mk. In every window, all odd offsets are composite for large k, and each missing even site is composite by its guard. The remaining forms Mk+c_i+a have no fixed prime divisor in their product: primes dividing M were excluded individually, while every other prime exceeds N and thus cannot exclude every class of k using only N forms. Positive slope and disjoint sites satisfy Dickson's hypotheses. Infinitely many k yield the desired simultaneous layout.

Among schemes that guard the missing even sites using only primes larger than D, B is optimal: in the widest-in-hole-count window each one of those primes can divide at most one missing site. Small-prime reusable covers can lower the budget further; this optimality does not restrict them.

## What the crossovers buy

The six-gap marginals and opposite apices are preserved *at the displayed absolute scale*, not just up to a similarity. Separate translations use the same signed CRT lesson as the ±2 modular seam: asking for one accidental common phase is an unnecessary constraint when independently movable charts can be marked first. Sharing each guard across windows is the two-projection/reused-pivot move: cost is the largest active block, not the sum of blocks. Unlike replacing an erased gap, neither transformation changes the local input word. There is no unconditional prime-pattern claim.
