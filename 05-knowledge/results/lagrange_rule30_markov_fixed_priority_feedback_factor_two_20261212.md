# Rule 30 feedback can halve even the best mask-dependent fixed-priority cost

**Proved.** There are fully supported stationary homogeneous memory-two chains for which the optimal sequential literal decoder of one OR mask uses approximately w/3 reads, but every fixed-priority decoder uses approximately 2w/3, even if it sees the *whole mask before choosing its priority order*. More precisely, for every small δ>0 one can choose a fixed positive ε sufficiently small (depending on δ, not on w) so that as w→∞ the densities are 1/3+O(δ) and 2/3+O(δ), respectively. The factor-two limit is sharp. This extends [Hardy's near-011 endpoint gap](https://github.com/eliottcassidy2000/math/commit/fe4508166002ccbcfc41af6c5edaadd0222b4552) from endpoint-only decision trees to *all* fixed priority orders. It separates feedback from [the small finite-gap example](https://github.com/eliottcassidy2000/math/commit/dffc48e5b1fbd27428520fb89c3a3077a8f06df9), not parallel batches or two-mask corruption.

## Make the phase mix faster than the mask exposes it

Use the noiseless rule append 0 after 11 and 1 otherwise. Deviate with probability δ in contexts 00,01,11, and with probability ε in context 10. The positive four-state chain is stationary and fully supported. The only transition creating a 00 edge from a non-00 pair is 10→00, so in stationarity π(00)(1−δ)=π(10)ε and π(00)=O(ε). For the width-w cut-and-close ring, if A counts zero mask edges, E A≤wπ(00)+1.

When an interval has no observed OR zeros, transitions inside it are those of the substochastic matrix Qε on states 01,11,10 (the 00 transitions are forbidden). In rows and columns in that order,
$$
Q_\varepsilon=\begin{pmatrix}
0&1-\delta&\delta\\
0&\delta&1-\delta\\
1-\varepsilon&0&0
\end{pmatrix}.
$$
At ε=0 this is primitive and doubly stochastic, so Q₀^L tends entrywise to the uniform matrix as L→∞. Fix L=L(δ) large enough that every midpoint of a length-2L Q₀ bridge, for **every** allowed pair of endpoints, has probability at most 1/3+δ/2 of being in state 10. For this fixed L, take ε>0 sufficiently small that the same upper bound with δ in place of δ/2 holds for Qε, by continuity of the nine ratios
$$
\Pr(S_i=10\mid S_{i-L}=u,S_{i+L}=v,\,\text{no }00)
=\frac{(Q_\varepsilon^L)_{u,10}(Q_\varepsilon^L)_{10,v}}{(Q_\varepsilon^{2L})_{u,v}}.
$$
This ratio uses actual conditioned endpoints, not a stationary approximation for a random gap.

For any revealed full mask, at any site more than L+2 from a mask zero and the linear cut, the conditional chance that its input bit is zero is consequently ≤1/3+δ. To prove this condition further on its outside bits and the two bridge states; the Markov property fixes the internal weight to a Qε bridge, as the local mask is all ones. The bound is uniform in the conditioning states and survives averaging them out. The number of sites (or neighboring edges) where the certificate cannot be used is O(L(A+1)). Choose ε still smaller if necessary so Lπ(00)=O(δ), with ε≤δ.

## Why seeing the mask first does not rescue a fixed priority

A fixed-priority policy picks the order from the full mask but not from the literal replies. It can skip a site if already known. At most 4A sites are pinned by the mask itself. Any additional skipped input site must be a one next to an already read zero: if no such zero pins it, changing only that bit gives a legal alternative of positive probability. Charge each skipped one to its edge with an earlier zero in the priority order. Each edge can serve at most once, and its earlier endpoint is determined by the mask alone. On a certified edge, the conditional probability that earlier endpoint is zero is at most 1/3+δ, regardless of the chosen order. Using the trivial bound on the other edges yields
$$
E[\text{fixed-priority cost}]\ge (2/3-O(\delta))w-O(L).
$$
This argument even allows choosing the entire priority order based on the prior and any mask information, and averaging randomized orders.

## Feedback attains the other density

The center-first chunk policy from Hardy is exact and satisfies cost ≤w/3+4D+4 pointwise, with D the number of deviations from the noiseless rule. Every transition here deviates with probability at most δ, so its expected cost is ≤(1/3+4δ)w+4. Conversely the free zeros all have to be read, and the stationary single-site zero mass tends to 1/3 as ε→0 at fixed δ, while the mask can pin only O(εw+1) of them. A fixed left-to-right priority, which is an endpoint sweep, also has cost at most twice the optimal expected cost plus one by Hardy's certificate bound. This proves the two limiting densities and sharp factor two in the order: fix transition probabilities, send width to infinity, then make δ small with ε chosen sufficiently smaller. The late mask markers may be numerous; the proof never assumes an all-one mask.

As a finite check, at δ=1/10, ε=10^−6, L=100 each of the nine midpoint probabilities lies between 299/900 and 301/900 by exact integer products of 10⁶Qε, not a simulated posterior. The theorem concerns iid innovations in the chosen source chain, not IID sources or the later rows of a specific Rule 30 seed.
