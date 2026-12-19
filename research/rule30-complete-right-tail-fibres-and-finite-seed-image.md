# Exact Rule 30 predecessor counts from the right tail

Combine the [right-to-left guard decoder](https://github.com/eliottcassidy2000/math/blob/ce29621039f89498db3dcda04ed7851882b8dd55/research/rule30-one-step-right-guards-fibonacci-monoid.md) with the [three-predecessor rigidity](https://github.com/eliottcassidy2000/math/blob/7abded40ae4aefac7524ac61a909ce33bca62376/research/rule30-all-one-step-merge-fibres-and-ring-image-count.md). This gives a full trichotomy on the bi-infinite line:
- **One predecessor** if the output contains synchronizing guards arbitrarily far to the right.
- **Three predecessors** if the output is eventually all one to the right.
- **Two predecessors** in every other case.

A guard is the word 0 1^(3j+1) 0 b in right-to-left read order. The first case forces each particular predecessor bit by taking a guard beyond it. In the third case take a site strictly to the right of every guard. From that site to any finite right boundary the subset of possible predecessor boundary pairs has at least two elements, by the exact guard classification. These finite subsets are nested as the right endpoint increases, and every pair in their intersection is realized by a full predecessor, by compactness and left-permutive continuation. Thus at least two predecessors exist there. The triple-fibre result then excludes three unless the right tail is all one. Existence in all cases follows by filling any prescribed finite output interval backward and using compactness. The characterization does not rely on measure or typicality.

## Exact finite-seed one-step image language

Every finite nonzero output has two full-line predecessors, since its right tail is all zero and has no guards arbitrarily far out. They have constant 0 and constant 1 right tails respectively: the zero-output backward transition has only two recurrent states, 00 and 11, and a semi-infinite zero-output tail cannot include a transient boundary state (such a state would need a transient path arbitrarily many steps to its right). Only the right-zero branch can be finitely supported.

Trim the zero padding of the finite nonzero output and let its remaining length be n; both endpoints are one. Read this word right-to-left, starting the predecessor boundary at 00. The backward pair maps, on state order 00,01,10,11, are
    T0 = (00,10,11,11)
    T1 = (10,00,01,01).
The right-zero predecessor is finitely supported iff the state after the word is 00: further zeros on the left cannot send a nonzero pair to 00. For n≥2 the first 1 fixes the starting state of the interior at 10, while the final 1 requires state 01 before it. With adjacency matrix M counting both labelled transitions, the desired count is (M^(n−2))_(10,01). Here M² is the all-ones matrix (from each pair to each pair there is exactly one two-bit word). Consequently **exactly one quarter of all trimmed words of each length n≥4 are one-step images of a finite seed**: there are 2^(n−4), out of 2^(n−2). The length-three exception is the lone word 111; lengths one and two contribute none. When it exists the finite predecessor is unique.

This exact guard/finite-image distinction corresponds to the [marked right-seam read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), [guarded address language](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md), and [finite state versus persistent memory](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md). It is an inverse theorem about complete output rows. It is not a stationary-center trace theorem and does not settle a [Rule 30 prize](https://rule30prize.org/).
