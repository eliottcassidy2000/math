# Sharp ternary coupling loss at the local-rule transfer seam

2026-12-23. Read the proof-level transfer mechanism of Anthropic crypto-notes [000216](https://github.com/anthropics/crypto-notes/tree/main/notes/000216-cubic-bisection-tree-bound): README, tree.tex, trade.tex, transfer.tex, design.tex. Their binary trade replaces all independent random lifts of one graph vertex by one common uniform threshold. This preserves every conditional binary marginal and cannot increase any edge's disagreement probability. It also retains radius locality. The paper separately gives a computer-assisted improved local rule; I have not run its computation or Lean proof. This note isolates a sharp limitation and a safe generalization of the binary trade, as pure combinatorics and probability.

## Simultaneous ternary coupling

Given an arbitrary finite family of distributions p_v on three colors, put TV(p,q)=sum_i |p_i-q_i|/2. There is one joint coupling C_v with these marginals satisfying, SIMULTANEOUSLY for every pair,

                      Pr(C_u != C_v) <= (4/3) TV(p_u,p_v).

The constant 4/3 is optimal even for three sites, and even with all distributions arbitrarily close to one another.

Construction: choose a uniformly random permutation of the three colors and a common uniform U in [0,1]. Use inverse CDF in that randomized order for each site. For a fixed order (a,b,c), the two thresholds of distribution p are p_a and 1-p_c. If both threshold comparisons agree with those of q, both sites have the same color. So the disagreement event lies in the union of two intervals of respective lengths |p_a-q_a| and |p_c-q_c|. Averaging, every coordinate appears among the first and last positions with probability 2/3. The stated bound follows. All marginals are preserved by inverse CDF conditional on each permutation. The same shared order and uniform number works for arbitrary families and all graph edges.

Sharpness: on three sites let r_i be uniform on the two colors other than i. No outcome drawn from any joint coupling can have all three sites equal, so at least two of the three pairs disagree. Each pair's TV is 1/2. Summing requires ratio at least 2/(3/2)=4/3. A joint coupling achieves this: pick i uniformly; all sites other than i receive color i; site i chooses uniformly one of the other colors. This is symmetric, preserves every r_i, and has exactly two broken edges.

For arbitrarily small epsilon in (0,1], replace r_i by p_i=(1-epsilon)q+epsilon r_i with a common distribution q. The probability of complete agreement is at most sum_j min_i p_i(j)=1-epsilon. Thus expected disagreements >=2epsilon, whereas sum of pair TVs is 3epsilon/2. Mixture of shared q with the previous coupling attains both bounds. The obstruction persists at arbitrarily small discrepancies; it is not a high-noise exception.

## Exact k-color graph version: cycles, Petersen, and general transitive carriers

Let G be a connected vertex-transitive graph on k>=2 vertices, degree d, and give a site i the uniform distribution r_i on the k-1 labels other than i. Again let p_i=(1-epsilon)q+epsilon r_i. Then

          min E[number of disagreeing edges] = d epsilon.
          sum over edges TV(p_i,p_j) = d k epsilon/(2(k-1)).
          ratio = 2(k-1)/k.

The equality is a graph theorem with an explicit joint coupling. Every nonconstant coloring has at least lambda(G)=d disagreeing edges (take any color class cut). The probability of complete agreement is <=1-epsilon by the same min-marginal argument. For the upper bound use the common-q outcome with probability 1-epsilon; otherwise pick i uniformly, give every other vertex label i, and give vertex i a uniform other label. Exactly d edges disagree in the latter outcome, and the marginal at a named site is uniform on its k-1 allowed labels. An elementary proof of lambda=d for connected vertex-transitive graphs is in our note 86fbb0f6 (for a minimum cut shore, intersecting distinct automorphic images contradict minimality by cut submodularity; hence translates are equal or disjoint, and uniform internal degree implies the lower bound d). The same argument works for a transitive automorphism group, not only translations.

Examples:
- C3: degree2, pairwise prediction 3epsilon/2, exact 2epsilon; ratio 4/3.
- C5: degree2, prediction 5epsilon/4, exact 2epsilon; ratio 8/5.
- K4: degree3, prediction 2epsilon, exact 3epsilon; ratio 3/2.
- Petersen: ten labels, degree3, prediction 5epsilon/3, exact 3epsilon; ratio 9/5.
This distinguishes degree-two and degree-three carriers, and the same missing-label obstruction becomes arbitrarily close to factor two at growing order. It is not a restriction on coloring number or on bisection of these graphs: the marginals are specified and may vary from site to site.

For general color count k, a simple shared rejection sequence gives a universal upper D<=2 TV/(1+TV): draw independent uniform label proposals with independent uniform thresholds; each site accepts its first proposal passing its marginal probability. The first proposal accepted by either of a pair is accepted by both with probability (1-TV)/(1+TV); if accepted by both the labels agree, which proves the upper bound. It preserves marginal p since the acceptance probability for a given label is p_j/k. This gives a simultaneous coupling on any finite family. The graph examples show that a universal linear factor less than 2(k-1)/k is impossible. We do not claim the exact best linear factor for general k>=4.

## Why a ternary magnitude register is different

If the three colors are ordered levels 0,1,2 and disagreement is charged by |C_u-C_v| instead of the indicator, the original common threshold construction in FIXED order minimizes the pairwise expected cost simultaneously. The identity

 |a-b| = |1[a>=1]-1[b>=1]| + |1[a>=2]-1[b>=2]|

gives a lower bound from the two marginal threshold probabilities; shared uniforms achieve it for every pair. The same proof works for every finite ordered alphabet with nonnegative weights on successive thresholds. This preserves both coarse boundary reads, rather than claiming that three colors admit the binary Hamming coupling.

In the language of the Gilbreath diagram, distinguishing zero, one, and hot magnitude via *two ordered threshold walls* admits a lossless coupling of their weighted threshold-distance objective. Demanding exact three-way color coalescence uses Hamming disagreement and incurs the sharp ternary factor 4/3 in the worst case. This is a precise limitation on transplanting the local binary proof of 000216 to multiple orange shades. It does not say that a local rule with more labels cannot work by another mechanism.

The four-color square and three-color triangle are not interchangeable: even for the same TV distance the graph-dependent total charge is dictated by a collective cut, not separate pair witnesses.

## Archival joins and continuation

- March S116k5 snarks as primes / Petersen's irreducible chromatic obstruction (1e11f50c): here the named Petersen carrier has exact collective coupling ratio 9/5, not another claim about 3-edge-coloring.
- June Bass/Ihara cut-cycle split on C5, K4, Petersen (f9d3b386): the same three graphs distinguish the expected cut cost, but the invariant is minimum edge-cut under fixed marginal laws, not Ihara zeta.
- March S62 Paley Ising chord-pair Hessian orbits (4f9b2e39): changing the collective coupling changes the energy, even though all individual marginals and all pairwise TV lower bounds stay fixed. The theorem is a concrete finite source of a collective energy defect rather than a numerical critical-temperature analogy.
- Gauss's exact-versus-binary-readiness mixed frontier c4de3402 separates preserving magnitudes from staying in a closed set. The ordered threshold coupling gives a way to formulate a three-level extension without silently treating orange subclasses as independent.

Note 216's transfer proof itself is binary; we are not asserting the improved cubic bisection constant for ternary partitioning. Reading ledger part 2 follows part 1 (000218 in eaffb340); the remaining substantive computation sections of 216 and notes 215,217 remain separate reading tasks.
