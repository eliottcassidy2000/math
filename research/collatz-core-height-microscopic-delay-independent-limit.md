# Microscopic core-height delay is independent of the diffusive repayment clock

2026-12-26. Extend the [tight physical core/height comparison](https://github.com/eliottcassidy2000/math/commit/f0c5331b89913b3ffce489129a32001b1d03ee48) to a joint Gaussian and microscopic limit. The result is on a growing actual positive odd-source bank; it neither proves pointwise firing nor ordinary Collatz convergence.

Use the same physical rail n=4·8^ell a−5, spill x=4·9^ell a−5, height and odd lexicographic core stopping times tau_h,tau_c, and source budget (log2 Y_ell−c ell)/sqrt(ell)->infinity in the cited proof. Put A=log2(9/8), B=log2 3, gamma=1−B/2, c=A/gamma. Let K_h count completed local strict height records before the first physical repayment (same definition as in the [joint renewal law](https://github.com/eliottcassidy2000/math/commit/5aa19a8461c399a569632c7ec25e83d14bcf9f2b)).

**Theorem.** There is an integer-valued random variable D with exponential tails such that
```
((K_h−A ell/h)/sqrt(ell), (tau_h−c ell)/sqrt(ell), tau_c−tau_h)
 ==> (Z_1,Z_2,D),
```
where (Z_1,Z_2) has the earlier bivariate Gaussian covariance (h is the mean strict ladder-height increment), and is independent of D. Replacing tau_h and the record count by their core-clock versions leaves this joint limit unchanged. The limiting positive tail has the exact identity
```
Pr(D=t+1) = (1/2) Pr(D=t)   for every integer t>=6.
```
The negative delay is not asserted geometric.

## 1. A marked block renewal and the limit at fixed microscopic scale

After the three forced odd inputs, take successive blocks consisting of r odd inputs followed by one even input. In the fair finite-word comparison their independent lengths r+1 have p_r=2^(-r-1), r>=0. In base-two relative height H the block displacement is Y_r=(B−1)r−1. At an odd run the core grows by 3 at each odd step (the oddpart of x+1 is tripled), so a first core crossing can occur only at its start. The ideal core condition at block start is r>=1 and H<r−2, whereas first physical crossing occurs at a block start with H<0. Equality decisions are irrelevant in the renewal limit, as shown below. At the three forced initial positions the probability of a premature crossing vanishes by the earlier long-run/large-gap estimate, so one can restart the fair block model at the artificial boundary after those bits.

Y_r has negative mean (E r=1), and its strict descending ladder height U is in (0,1] because each block falls by at most one. It has a nonarithmetic distribution: with positive probability the very first block gives ladder height 1, and with positive probability it gives 2−B, whose ratio to 1 is irrational (3 cannot be a power of 2 with rational exponent). The ladder increments are iid by strong Markov; E U is positive and finite. The elementary nonlattice renewal excess theorem therefore gives the limiting overshoot below any fixed upper barrier as initial height tends to infinity, with continuous (absolutely continuous) distribution on [0,1] having density Pr(U>u)/E U. This is the standard forward excess of the strict descending ladder sum, not the residual life of an unmarked arbitrary time.

Fix a cutoff k>2 above the physical wall. The previous strip-occupation proof applied directly to fair blocks says that the chance of any earlier core event before first descent below k is O(2^-k), uniformly in the starting height. At that descent the relative height is k minus the overshoot, and subsequent blocks are independent of all earlier blocks. Start both stopping clocks anew there. For each fixed k, the overshoot converges to the continuous ladder excess law, and the subsequent block path can be truncated at a finite number of steps with arbitrarily small error (negative drift, geometric wait for eventual odd input below −1). For any finite block path, a decision boundary in the starting height is just one of finitely many translated thresholds 0 or r−2. It has zero probability under that continuous excess law, also allowing the vanishing physical affine error. Thus the truncated signed delay converges in distribution, supported on integers.

If k is increased the resulting truncated-restart laws differ in total variation by at most O(2^(-min k)): compare both with the actual ideal walk begun at arbitrarily high level, discarding the respective earlier-core events. Hence as k->infinity they converge in total variation to a unique integer law D. The earlier tight-clock argument gives its exponential tails. The same common finite-source parity coupling, uniform affine approximation, and J+O(log ell) window in the cited proof transfer this limiting law to positive integers. At each fixed cutoff only a finite tight number of further bits is needed; no infinitely long independent integer-orbit continuation has been introduced.

## 2. Separation from the macroscopic Gaussian

Insert an intermediate preterminal height barrier k_ell=ell^(1/4) into the ideal walk. Its first downward crossing is again a block boundary (only the last even step of a block decreases height), and the residual height is in [k_ell−1,k_ell). The chance of a core event before this crossing is O(2^-k_ell). The remaining physical passage takes O_p(k_ell+1) shortcut steps by negative drift and a Hoeffding bound in the underlying fair-bit walk. We can use the earlier physical/ideal logarithmic threshold comparison with a fixed unit margin: at each first boundary crossing the fresh future passage through a bounded margin has tight duration. The earlier uniform affine estimate and common prefix ensure the corresponding physical timing errors are O_p(1), and every record changes the local-count coordinate by at most one per shortcut step.

Thus the normalized Gaussian pair is, up to o_p(1), determined by ideal bits through the intermediate crossing (with the local records read from those bits, which agree exactly with the physical marks on the horizon). These bits form a stopped sigma field. Conditional on this field, the future ideal blocks are fresh and start at a height in [k_ell−1,k_ell); the limit law of their signed delay is D, uniformly over that bounded interval as k_ell->infinity. The latter follows from the all-real-height renewal convergence just proved at each fixed cutoff, followed by k->infinity. In particular for any integer d, the conditional probability of delay d tends uniformly to Pr(D=d). Taking expectations against any bounded continuous test of the normalized stopped pair yields factorization. The difference between the physical and ideal microscopic decisions vanishes by the fixed-cutoff continuous-overshoot argument, even though their endpoints are not exactly the same float thresholds. This proves the asserted joint product law; no extra independence assumption is imposed on a fixed orbit.

## 3. The exact geometrical positive tail and a full Bellman prescription

On the event of no core crossing before first physical descent, the height at that descent is H in [-1,0) in the ideal walk (and the endpoints have probability zero in the renewal limit). From then on write G(z)=1/(2−z), the pgf of the waiting time to the first odd input once H<−1: a block with r=0 has one even step with probability 1/2, while every r>=1 gives an immediate core drop.

For -1<H<0 the only possibilities before a core drop are:
- r>=2, probability 1/4, immediate core hit;
- r=0, probability 1/2, one step to H−1<-1 and then the geometric wait;
- r=1, probability 1/4, two steps to H−delta, delta=2−B>0.

As 3 delta>1, at most three of the last type can pass before the height drops below −1. Let q=min{k>=1:H−k delta<−1}, so q is 1,2 or 3 outside the finitely many threshold equalities. The pgf for further core delay from this H is
```
F_H(z) = (1/4 + z G(z)/2) sum_(j=0)^(q−1) (z²/4)^j
          + (z²/4)^q G(z).
```
This is a polynomial of degree at most 4 plus a linear combination of shifted copies z^s G(z), s<=6. Every coefficient for t>=6 hence drops by exactly a factor two from t to t+1. Mixing against the limiting physical overshoot with the no-prior-core event yields the same relation for the unconditioned positive delay D. The law has a nontrivial positive side: from sufficiently large cutoff the chance of no earlier core drop is positive, and a consecutive even block sequence to physical crossing has positive probability; the independent next even bit can delay the odd core crossing.

For a computational prescription of the **whole** signed law, at arbitrary initial height H let P_H(z) be the height-hitting pgf, equal to 1 for H<0 and otherwise sum_r p_r z^(r+1) P_(H+Y_r)(z). Let C_H(z) be the core-hitting pgf, using the r>=1 and H<r−2 immediate-hit gate and otherwise continuing at H+Y_r with length r+1. For H<0 set D_H(z)=C_H(z). For H>=0,
```
D_H(z) = sum_(r qualifies) p_r z^(-r-1) P_(H+Y_r)(z^(-1))
        + sum_(r does not qualify) p_r D_(H+Y_r)(z).
```
Take z on the unit circle or coefficients of the associated probability laws, avoiding any claim of a global generating function outside a proven convergence annulus. The fixed-cutoff restart with limiting ladder excess gives the unique high-start limit of these laws. This is a constructive renewal characterization, not a numerical evaluation of all probabilities.

## Archive comparison and scope

The [critical gauge](https://github.com/eliottcassidy2000/each-problem/commit/7db28314e56de82f69ed5841bbd37af7f8e5b59e), [first core-drop spill density](https://github.com/eliottcassidy2000/each-problem/commit/bcd8db7ea802f2aac6de4342728639d3e9d3b85b) and [earlier physical renewal clock](https://github.com/eliottcassidy2000/math/commit/5aa19a8461c399a569632c7ec25e83d14bcf9f2b) retain distinct stop marks. [Atomic tail reset](https://github.com/eliottcassidy2000/math/blob/9b4e1d914b0c90a34822b44105ba7215e0e34c90/05-knowledge/results/atomic_tail_reset_20261029/ATOMIC.md), [Pell moving-rung clock](https://github.com/eliottcassidy2000/math/blob/9b4e1d914b0c90a34822b44105ba7215e0e34c90/research/collatz-pell-growing-rung-gaussian-first-drop.md), and [first termination ledger](https://github.com/eliottcassidy2000/math/commit/6f078dca77fb7e012b245b808b124f9daf7b419e) motivate retaining a stopping sigma field rather than treating the next marginal as an independent sample. The microscopic mark does not produce a new diffusive coordinate, but its nontrivial renewal law survives independently of the two Gaussian clocks.

No uniform fixed-a or pointwise descent theorem is obtained.
