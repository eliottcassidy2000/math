# Riemann's hypothesis as recursive balance of ordinary tournament heights

November 30, 2026. Exact encodings, the equivalence below, and the one-factor obstruction are proved. The three-factor global matching is a finite test and a proposed next lemma. This is not an independent proof of RH or a recoding of every step in Alpöge's Lean argument.

## 1. From an Euler factor to physical tournament flips

A cell is the triple 0→1→2 with the third arc either 0→2 or 2→0. Its ordinary Hamiltonian path count is respectively 1 or 3. Its ordered two-slot path-cover count Q (including empty slots) is respectively 8 or 12, from the six proper ordered splits and two copies of its Hamiltonian count. Cells are glued by ordinal join, so H and Q multiply. For two strong boards with independently editable cells, add the same two-vertex gate to both boards: a→b→T→a. The new board has H'=H(T)+Q(T). A spanning path either runs from b to a through T or uses a,b consecutively with the rest split into two slots. Consequently, a length-j tape with k active cells has a **strong** ordinary board of order 3j+2 and height

    F_j(k) = 3^k + 8^(j−k)12^k = 3^k (1+2^(3j−k)).

It is strictly increasing in k: the two summands increase by factors 3 and 3/2 respectively upon activating one more cell. The chosen cell arc is a physical single-arc move and no frame arcs are changed.

At address n activate a cell on the positive or negative board according as μ(n)=+1 or −1; for 0 neither is active. In the two prefixes of length j, define d(j) as the minimum number of designated cell-arc reversals needed to equalize their **ordinary** Hamiltonian path counts. Then

    d(j) = |#active positive − #active negative| = |M(j)|.

A single reversal changes the signed imbalance by one, and erasing exactly the excess active cells attains the bound. This is a distance in the designated subgraph, not necessarily the global edit metric with arbitrary arcs allowed. The gate avoids treating strong-component count factorization as the whole final board.

The arithmetic rule does not require an oracle for μ. Seed address 1 positive and use each prime p once, making the sign-switched dilation n→pn of the board of earlier addresses, stopping copies at a chosen cutoff. Keep both children. They have disjoint supports because previous addresses were p-free. This recursion is multiplication of the finite Euler factors (1−p^(−s)), realized on physical cell arcs. The addresses that survive after all relevant primes are exactly the squarefree integers; their signs are parity of their path through the prime-subset cube. See [Björner's squarefree complex](https://people.kth.se/~bjorner/files/betti7.1.pdf) for the underlying arithmetic complex and the repo's [earlier tournament zeta notes](../../../07-reflections/riemann-zeta-tournament.md) for the different ordinary-cycle-zeta construction. Here an address multiplies under copying; ordinary cycle length does not.

## 2. A dyadic fractal with one four-number rule

Summarize any consecutive interval I of the two tapes by (n,S,T,E): its size, final signed imbalance, sum of all within-I prefix imbalances, and sum of their squares. The summary for a single sign e∈{−1,0,1} is (1,e,e,e²). Concatenate adjacent intervals L and R. The exact update is

    n = nL+nR
    S = SL+SR
    T = TL+TR+nR SL
    E = EL+ER+2 SL TR+nR SL².

Within the right child every prefix is translated by SL. Thus the same affine shear glues every dyadic parent, regardless of scale. The root energy E(N) is the sum of the squared edit distances d(1),...,d(N). It is measured solely by the ordinary heights of the prefix boards and their allowed arcs, without needing a spectral assumption on the tournament.

There is also an explicit recursive arc-cancellation schedule. In each child cancel opposite charges and expose only its one-sign survivors in order. If the exposed signs differ, pair the last remaining left site with the first remaining right site and repeat. Erase both active arc orientations at a paired set of sites. The pairs at a node are nested, and do not cross pairs inside a child: no survivor is inside an already cancelled interval, an invariant of this merge. Pairing in this way leaves exactly |S| at each assembled root. Cancellations for one prefix are computed on that prefix only (a later prefix can change the chosen matching). Terminology: this is a recursive geometry of actual arcs, not a claim of scale invariance of the Möbius signs.

## 3. An exact RH proof interface

**Equivalence.** RH holds if and only if the energies of these tournament roots at powers of two satisfy E(N)=O_ε(N^(2+ε)) for every ε>0. The forward implication is the standard Littlewood bound M(x)=O_ε(x^(1/2+ε)) under RH, followed by squaring (halve the input ε) and summing. See [Titchmarsh, §14.25](https://sites.math.rutgers.edu/~zeilberg/EM18/TitchmarshZeta.pdf). The reverse is not simply taking a maximum of the distances. For Re s=σ>1 and then by continuation, Euler-factor copying gives

    1/ζ(s) = s ∫_1^∞ M(floor x) x^(−s−1) dx.

On [X,2X], X dyadic, Cauchy–Schwarz bounds the absolute integral contribution, without s, by O_ε(X^(1/2−σ+ε/2)). Use E(2X) for the first squared sum and integrate x^(−2σ−2) for the other. Summing over windows proves locally uniform holomorphic continuation to Re s>1/2, so no zeta zero is there; the functional equation gives RH. More generally an off-line zero with real part β>1/2 forces limsup over dyadic N of log E(N)/log N ≥1+2β, by exactly the same argument with a purported smaller exponent. An on-line zero also forces a lower limsup of at least 2. Thus the certified RH gives the exact energy exponent 2, not a uniform O(N²) claim.

A weaker statement on the **same** boards, E(N)=o(N³) along dyadic N, is equivalent to the prime number theorem. Use its standard Mertens formulation M(x)=o(x). For the nontrivial direction, a violation |M(n)|≥δn entails |M(j)|≥δn/2 throughout the last floor(δn/2) positions because each leaf step has absolute size at most one. Hence the dyadic root just above n has E(N)≫_δ N³. This explains why using the size of a single root summary without a transform is insufficient for the RH exponent: the same local Lipschitz argument at E=O(N^(2+ε)) only bounds the worst prefix at scale N^(2/3+ε/3).

This is a precise interface with the [Lean-verified RH](https://leanprover-community.github.io/blog/posts/riemann-hypothesis/): its zero exclusion implies the claimed edit-energy bound on the recursively glued boards, and the reverse argument translates a putative off-line zero into excessive energy at infinitely many scales. The analytic proof is an input on the forward side. In particular no inert-prime theta lift or Hermitian-lattice slope inequality has been identified here with a local tournament move.

## 4. Compile an explicit output of the verified proof, bit by bit

A second tournament tape takes the analytic proof closer to its literal output. The [independently checked compact Lean development](https://math.mit.edu/~drew/shortgrh/) derives Schoenfeld's |ψ(x)−x|<√x log²x/(8π) for x≥73.2. Here ψ(x)=Σ_(p^e≤x) log p. At binary precision B=2^b, an address n carries B negative triangle cells and w_B(n) positive triangle cells, where w_B(p^e)=floor(B log p) and other w_B=0. Pad each track at each address to the same length B L_n, with L_n any integer greater than 1+log(max(2,n)). Give the prefix pair the same strong shell as in Section 1. The minimum designated balance edits d_B(n) are again exactly the difference in active-cell counts, in absolute value. Consequently

    |d_B(n)/B − |ψ(n)−n|| ≤ K(n)/B
    d_B(n) < B √n log²n/(8π) + K(n)  for n≥74,

where K(n) counts prime powers at most n. The first bound is just the triangle inequality and floor error, and the second compiles the cited theorem into a certified arc budget at every precision. No Möbius intermediate is needed for this translation.

The local precision move copies each cell twice. At each prime-power address add at most one positive active cell, according to the next binary digit of log p. Formally w_2B(p^e)−2w_B(p^e)∈{0,1}, and the same bit is used for every e. The negative side simply doubles. The reserve capacity supplies a dormant cell when the bit is 1. The spatial move n→pn along a fixed prime-power chain reuses its log-p readout. Thus spatial dyadic gluing, multiplicative prime chains, and binary-precision refinement are distinct exact recursive operations, rather than visual analogies. Taking B≥N at root length N incurs at most one unit of error in the normalized budget for every n≤N. These operations compile the *output inequality* of the proof, not the internal theta-lift argument.

## 5. Why simply deleting Euler-factor siblings cannot be the proof

Restrict cancellation to pairs of opposite signs at addresses whose prime subsets differ by just one element. Equivalently one of the two addresses is obtained by multiplying the other by one prime. For any prime q in (N/2,N], the only possible partner among the active sites is 1: a larger multiple is outside the board. This is true even when **all** primes are allowed and every permitted move is globally coordinated. At most one of those sites can cancel, so every such matching leaves at least π(N)−π(N/2)−1 ≍N/log N sites. The same argument works even if all comparable opposite-sign sites are allowed. This is much larger than the RH-sized optimum. There is a distinction between recursive *creation* by a single Euler factor and any local *deletion* process that certifies square-root cancellation.

The prime-leaf obstruction can be removed by the first larger odd radius in the factor cube. For each ℓ∈{2,3,5} use even-sign addresses ℓr with r prime in (N/(2ℓ),N/ℓ] and r>5. All lie in (N/2,N], and the three sets are disjoint by unique factorization. Their size is asymptotic to

    (1/2+1/3+1/5) N/(2 log N) = (31/30) N/(2 log N).

By the prime number theorem this is eventually greater than the number of top-half primes. Match the ordered primes to any distinct such semiprimes. The factor operation is remove q and insert ℓ,r (three factor switches, not three tournament flips). The physical cancellation then erases one cell arc on each track, as before. This does not yet guarantee that the remaining sites can be matched at radius three.

The next concrete question is whether the bipartite graph between opposite signs at factor-set Hamming distance at most three always matches the smaller side. The replay verifies exact saturation for every N≤512 and at dyadic cuts through 4096. If true, this would give a genuinely local prime-factor realization of optimal cancellation, but still would not by itself prove a bound on the numerical imbalance. The analytic target after such a realization is an explicit small leftover or quantitative control across scales.

Run node replay.js for literal strong-board heights, the Euler and dyadic recursions, noncrossing cancellation, and the finite matching check.
