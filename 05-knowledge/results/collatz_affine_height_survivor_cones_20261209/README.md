# Collatz affine height caps and the true dyadic survivor count

2026-12-09. Builds on [the packet hierarchy](../collatz_euler_packet_hierarchy_20261209/README.md), [the prime-power cycle sieve](../collatz_stopping_zsigmondy_cycle_sieve_20261209/README.md), and [the tournament/Moore circuit dictionary](../collatz_moore_phase_quotient_20261209/README.md). These are finite-horizon theorems and an exact reformulation of the remaining arithmetic issue, not a Collatz proof. For context see [Lagarias's overview](https://arxiv.org/abs/2111.02635), [Rozier–Terracol on coefficient stopping and paradoxical prefixes](https://arxiv.org/abs/2502.00948), and [Tao on almost-bounded values for almost all orbits](https://arxiv.org/abs/1909.03562); the latter has a different, much deeper almost-all objective.

## Ordered transfer and a sharp height condition

Use the shortcut conventions T(n)=n/2 or (3n+1)/2. For a parity word w and a prefix of length j, write T_w^j(x)=P_j x+B_j, with P_j=3^{o_j}/2^j and o_j the number of odd steps. The one-bit transfer matrices on (x,1) are [[1/2,0],[0,1]] and [[3/2,1/2],[0,1]]. They do not commute. For example 110 and 101 have the same slope 9/8, but intercepts 5/8 and 7/8. The tensor product of the parity counts sees the slope; the ordered matrices are needed to recover the intercept.

Every length-k word is a single residue class mod 2^k. Inductively, adding 2^j to a representative with a known length-j word shifts its j-th image by the odd integer 3^{o_j}, so the two children have opposite next parities. Let r_k(w) be the least *positive* representative (2^k for residue zero), and define the real cap
\[
H(w)=\min_{j:\;P_j<1} \frac{B_j}{1-P_j},\quad \min\varnothing=\infty.
\]
The surviving positive integer seeds on this branch are exactly that residue class intersected with [1,H(w)]. This proves both directions because survival requires P_j x+B_j≥x at every prefix. In particular the branch can be deleted precisely when r_k(w)>H(w). Under refinement r_k is nondecreasing and H is nonincreasing. A positive counterexample to descent is exactly an infinite compatible branch whose least positive representatives stay bounded and never exceed the cap, with stabilized representative >1. A 2-adic path with unbounded least representatives is not a positive integer, even if all its affine tests pass. This is the missing projection in a pure entropy argument.

## Before the first slope drop: linear debt, polynomial height

The exact affine debt is
\[
B_j=\frac{P_j}{3}\sum_{\substack{0\le i<j\\w_i=1}} P_i^{-1}.
\]
If j is the *first* coefficient drop (P_j<1), every P_i≥1 for i<j. Thus B_j≤P_j o_j/3< j/3. At this first drop the height test x(1−P_j)>j/3 alone certifies true descent. For an elementary uniform version, 1−P_j≥2^{-j} gives the sufficient x≥j2^j/3.

More strongly [Matveev's lower bound for linear forms in logarithms](https://www.mathnet.ru/php/archive.phtml?jrnid=im&option_lang=eng&paperid=314&wshow=paper) applied to j log 2−o_j log 3 gives effective c>0 and finite μ with 1−P_j≥c j^{-μ} whenever P_j<1. If the logarithm is ≥1 the bound holds just by reducing c, and otherwise use 1−exp(−u)≥u/2. Hence x≥j^{μ+1}/(3c) suffices for first coefficient drop to give true descent (and the times agree because B_i≥0 before then). This separates two problems: forcing a drop by time x^δ for sufficiently small δ, and paying the +1 debt. The latter is covered on this horizon, the former is not. No claim is made that a first drop of arbitrary lateness suffices.

## Sharp survivor count at a full dyadic height scale

Set α=log 2/log 3 and let k be large. For x in [2^k,2^{k+1}), every first coefficient drop by k already gives true descent, by the preceding polynomial bound. Conversely if there is no such drop, B_j≥0 ensures no true descent by k. Thus the exact number of survivors in the shell, for all sufficiently large k, equals
\[
C_k=\#\{w\in\{0,1\}^k:\ o_j-\alpha j\ge0\text{ for every }j\le k\}.
\]
There is one seed per word in this shell, so no probabilistic independence of the seed and its trajectory is assumed. The proof yields a full dyadic window, not a claim about later words read along those same integers.

Let h(α)=−α log α−(1−α)log(1−α) and t=log(α/(1−α))>0. Tilt from uniform word counting to i.i.d. Bernoulli(α). For each event word, its weight in the count is e^{kh(α)} exp(−t S_k) relative to the tilted probability, where S_j=o_j−αj. The ballot/local estimate is
\[
\Pr_\alpha(\min_{j\le k} S_j\ge0,\ S_k\in[b,b+1)) \ll (b+2) k^{-3/2},\quad b\ge0 .
\]
This form follows by splitting the walk into thirds: first third survives a height-zero wall with probability O(k^{-1/2}); reversed final third must stay below b+1 with probability O((b+2)k^{-1/2}) by the finite-variance walk survival bound; conditional on both end thirds the independent middle third hits the necessary unit interval with probability O(k^{-1/2}) by the binomial local bound. The survival bound for the bounded centered walk and its negative is the standard fluctuation estimate with ladder-height renewal function O(1+b); see [Caravenna–Chaumont, section 3](https://arxiv.org/abs/1204.6148). Their finite-variance regime includes an affine lattice walk; the thirds argument only needs unit interval concentration and the survival estimates. Summing with exp(−tb) gives the upper bound.

For a matching lower bound, use r=ceil(αk) ones. Every such word has a nonnegative rotation obtained by starting after a minimum of its partial sums, since its total sum is positive. A word has at most k rotations, so C_k≥binom(k,r)/k. Stirling now gives
\[
 C_k\asymp e^{k h(\alpha)}k^{-3/2}
       =\frac{2^{0.949955527\ldots\,k}}{k^{3/2}}.
\]
This quantifies why exponential thinning of parity words is not elimination: an exponentially large number of genuine positive seeds still survive the whole logarithmic horizon. It does not show that any survives forever. The all-prefix slope-surviving 2-adic set also has Hausdorff dimension h(α)/log 2: the prefix count gives the upper bound; independently concatenating nonnegative length-k blocks gives subsets of dimensions log₂(C_k)/k. The parity coding is an isometry in the 2-adic prefix metric by the residue bijection. Even a precise dimension cannot decide which compatible paths have finite positive binary expansions.

## How to use this against the open problem

The natural next invariant is the pair (least positive residue, affine cap), rather than another average of the slope. The prior mod-49 drift removes a class of periodic returns, but does not by itself raise the dyadic least residue along arbitrary words. An all-seed proof would need deterministic coupling between further 2-adic lifts and real affine margin. Equivalently, it would suffice to prove that every seed >1 develops a first slope crossing within the polynomial horizon above (or a later crossing with debt small enough). Neither the tensor/entropy argument nor the synchronized modular sieve proves that.

The [replay](replay.js) follows all 262,142 seeds in shells k=1,…,17, comparing affine caps, exact stopping and coefficient stopping at shell depth. It also checks the direct sufficient integer-gap inequality through depth 500. These finite checks are separate from the asymptotic and polynomial guarantees.
