# Atomic Ferrers repair has an exact random-distance law

In the [Ferrers lattice of atomic port hops](https://github.com/eliottcassidy2000/math/blob/cc83176cefae5482cf4ab76852b0debf29ec99d2/research/tournament-31-fixed-gap-atomic-transport-ferrers-lattice.md), fix the number k of matched edges in a v-vertex gap. Put b=v−2k, n=k+b. The diagram coordinates are sorted a_i∈[0,b], or equivalently the strictly increasing k-subset positions e_i=a_i+i of {1,…,n}. For two independent uniformly chosen states let Δ_j be the difference of their counts of subset positions at most j. Then their atomic distance is

    Σ_(j=1)^n |Δ_j|.

This follows because each unit of displacement of a matched-position index crosses one cut j. Equal-sized ordered subsets minimize their transport by pairing in order: across each cut exactly the excess on that side crosses, and there are no oppositely directed crossings in the sorted pairing.

## A smaller transfer for the full distance histogram

Keep a polynomial state (j,u,w), where u and w are the two selected counts after scanning j positions. For each pair (a,c)∈{0,1}² append that choice, move to (j+1,u+a,w+c), and multiply by z^|u+a−w−c|. Start at (0,0,0) with weight one; keep only (n,k,k) at the end. The resulting polynomial counts ordered pairs of diagrams by atomic distance. Across fixed count profiles, take the product over named gaps. This retains the repair route metric rather than the single-step replacement histogram from the [four-state matching transfer](https://github.com/eliottcassidy2000/math/blob/0135ffe225fdd87cd27032aa936964e8e570e085/research/tournament-31-fixed-gap-full-batch-distance-transfer.md).

At a single cut j, the two counts are independent hypergeometric variables with probabilities h_j(u)=binom(j,u)binom(n−j,k−u)/binom(n,k). Hence the exact mean within one gap is

    Σ_j Σ_(u,w) |u−w| h_j(u)h_j(w).

For example at k=1 this gives b(b+2)/(3(b+1)), the mean distance between two uniform positions.

This result compares uniform states within a fixed local component; it neither assumes those states occur under the global three-clock constraints nor counts shortest schedules.
