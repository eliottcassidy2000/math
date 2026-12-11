# Fault-tolerant first-moment observers beyond the quarter barrier

The [universal marked observer bank](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/kaczynski_tournament_universal_marked_observer_first_moment_bank_20261211.md) reads w^T A v for physical sign columns w, using the first changed coefficient of the two spectra with the inter-observer arc flipped. For every fixed θ<5/18, every sufficiently large even n, and every known n-vertex tournament parent A, there are O_θ(n/log n) distinct fixed observers whose scalar reports recover every attachment v, even if a θ fraction of the reported scalars is arbitrarily corrupted. The number of readings remains order-optimal. An odd parent can use one auxiliary vertex with fixed known contacts, as described below.

The gain beyond a quarter comes from changing the law for the support-two directions that limit uniform sign observers, without sacrificing dense anti-concentration.

## 1. A signed graph of the only dangerous two-site images

For d=(v−v')/2∈{−1,0,1}^n nonzero put z=Ad. Modulo 2, A=I+J, which is its own inverse for even n, so z is nonzero. A one-site image never vanishes against a sign observer; a two-site image can vanish only if its two magnitudes agree. In that case the common magnitude is odd: otherwise d≡0 mod 2. And d mod 2 has support exactly the same two vertices i,j, because z has even mod-2 coordinate sum. Thus d itself is supported there.

For i,j to give such a direction, there must be σ_ij∈{±1} with A_ki=σ_ij A_kj for every k outside {i,j}. Form a signed undirected edge with that label. As d is proportional to e_i−σ_ij e_j, direct multiplication shows w^Tz is nonzero exactly when w_i=σ_ij w_j.

Every cycle not containing all n vertices is balanced: multiply its σ values using the row of a vertex outside that cycle. Therefore if the signed graph is unbalanced, an unbalanced simple cycle uses all n vertices. It cannot have a chord, which would decompose it into two balanced shorter cycles. Thus the entire graph in the unbalanced case is one spanning unbalanced cycle. In the balanced case choose a sign template g satisfying every edge. In the unbalanced case choose uniformly which edge to violate and satisfy the others. Every edge is then satisfied by the template with probability at least 1−1/n.

## 2. Bias the physical observers slightly toward the template

Independently per coordinate, take w_i=g_i with probability 2/3 and the opposite with probability 1/3. Equivalently, with probability 1/3 copy the template, otherwise use a fresh fair sign. For a two-site image of equal magnitudes the probability of a zero report is at most 4/9+1/(9n): if the template satisfies its edge, independent noise makes the two relative signs disagree with probability 4/9; otherwise the probability is 5/9.

For any z supported on at least three sites, condition on the template and on all but three nonzero coordinates. After absorbing coefficient signs, an equal weighted sum on three positive weights is an antichain of subsets. With probabilities each 1/3 or 2/3, every antichain has probability at most 4/9. Indeed a three-member antichain is the full singleton or doubleton level, whose maximum is 4/9 by direct substitution. A two-member antichain containing the modal pattern (mass 8/27) has second pattern at Hamming distance at least two (mass at most 2/27); without the mode each mass is at most 4/27. The singleton case is smaller. Thus every nonzero image has zero probability at most 4/9+1/(9n).

For support s large, use the copy-or-fair mixture and condition on which coordinates are fresh. A positive fraction of the support is fresh except with exponentially small probability. The usual fair antichain bound on those coordinates gives the stronger O(s^(-1/2)) upper bound for a zero. All estimates are uniform over the parent.

## 3. From separation to error correction

Draw m=C_θ n/log n independent observers from this law. There are exp(O(√n log n)) possible integer images z with support below √n, since every coordinate has magnitude at most n. For each, the number of zero reports has mean at most (4/9+1/(9n))m. The threshold m−2⌊θm⌋ stays a fixed positive fraction above that mean for all large n. Chernoff and a union bound exclude them all with positive probability. For the at most 3^n dense images, the probability of at least m−2⌊θm⌋ zeros is bounded by 2^m(O(n^(-1/4)))^(m−2⌊θm⌋). A sufficiently large C_θ makes the dense union bound tend to zero as well. Repeated sign columns may be excluded: each column has probability at most (2/3)^n, so a polynomial-size sample has no collision with high probability.

Consequently the code of scalar readings has Hamming distance >2⌊θm⌋. Nearest-codeword decoding is exact; no efficient decoding time is asserted. Each integer reading still has O(n²) possibilities, so the original Ω(n/log n) information lower bound applies even ignoring corruptions.

For an odd original parent, if the experiment permits one extra auxiliary vertex, give it known contacts with the parent and a fixed, chosen arc to the unknown attachment vertex. This turns the parent into an even one and the attachment into a sign column with one fixed coordinate. It avoids asking the user for a potentially corrupted anchor measurement. Without that auxiliary modification, this proof does not claim the full odd-parent fault bound or remove its possible antipodal kernel pair.

[Replay](https://github.com/eliottcassidy2000/math/blob/3085ac8014c2b1fb2d06f7cc92a3b10ca949e0e8/03-artifacts/scripts/hadamard_marked_observer_fault_tolerance_replay_20261211.cjs): all 32,832 labeled parents of even sizes 4 and 6 for the signed graph classification, plus 29,144 exact weighted sign tests on the small direction and parent sample.
