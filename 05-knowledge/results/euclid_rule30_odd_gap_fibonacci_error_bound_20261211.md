# A two-state Fibonacci bound for robust Rule 30 parity

This sharpens [Nemenyi's odd-gap parity read](https://github.com/eliottcassidy2000/math/blob/3050dbb25721bcc52553413f02bb32fa836e57a7/05-knowledge/results/nemenyi_rule30_odd_phase_robust_parity_20261211.md) for a fair unknown left tape, retaining both address parities and their shared bits instead of applying a union bound across them.

For 0<=z<=1 define
`rho(z)=(1+z+sqrt((1-z)^2+4))/4`,
and for 0<delta<1/4 set `I(delta)=sup_(0<z<1) [delta log(z)-log(rho(z))]`.
For each opposite-phase pair and either error sign, the probability of at most delta*n agreements or disagreements on n spokes is at most exp[-I(delta)n+o(n)], uniformly in the pair. Consequently the all-pairs exponentially long marked window can use every c<I(delta)/2. The same complement-quotient interpretation and correction threshold <delta*n/2 apply. This is not full-phase decoding.

## A state shared by neighboring reads

As in Nemenyi, shift the fair tape to y=F^s x, still fair on the unknown suffix because the moving-frame map is triangular and bijective on every prefix. Fix an odd gap d. The disagreement H_i=(F^d y)_i XOR y_i depends only on y through i−1. Let A_i be its binary derivative in y_(i−1), a function of the prefix through i−2. The odd-square identity says that this derivative has binary derivative 1 in y_(i−2). In particular, conditioned on the tape through i−2, the fresh fair bit y_(i−1) chooses between A_(i+1)=0,1 bijectively.

Let L_i be H_i for the lower disagreement tail, and 1−H_i for the lower agreement tail. Its derivative in y_(i−1) is A_i either way. If A_i=0, the cost L_i is fixed as the next state changes. If A_i=1, exactly one of the next states has cost zero. No Markov assumption about the costs or hidden prefix is made.

For 0<z<1, let v=(v0,v1)>0 be a Perron vector of the symmetric matrix M=(1/2)[[1,1],[1,z]], whose eigenvalue is rho(z). Its rows show v0>=v1. Condition on the tape through i−2. If A_i=0, E[z^L_i v_(A_(i+1))] is at most (v0+v1)/2. If A_i=1, it is at most (v0+z*v1)/2: the worst arrangement puts the zero cost with the larger continuation v0. In either case this is rho(z)*v_(A_i). Iteration gives E[z^(sum L_i)] <= (v0/v1)*rho(z)^m for m consecutive retained reads. Skip the finite head and at most two extra addresses so all fresh bits are fair. Applying Markov's inequality and optimizing z gives I(delta); a union bound over both signs and O(exp(2cn)) phase pairs, then Borel–Cantelli, gives the claimed uniform window.

The previous disjoint-parity bound corresponds to replacing rho(z) by sqrt((3+z^2)/4). The new rho is strictly smaller for 0<=z<1: after squaring the positive sides, the difference reduces to (3+z^2)^2-(1+z)^2(5−2z+z^2)=4(1−z)^2. For example delta=0.10 increases the allowed window exponent c from 0.018115 to 0.023472. As delta tends to zero the new c threshold tends to log(2/phi)/2=0.105968, versus 0.071921.

## The full fixed-pair exponent is sharp

At d=1, H_i=y_(i−1) OR y_(i−2). The agreement cost is the indicator of a consecutive pair of zero bits. For m reads, the probability of zero agreements is exactly Fibonacci_(m+3)/2^(m+1), by counting the m+1-bit words avoiding 00. Thus the fixed-pair exponential constant at delta=0 genuinely achieves rho(0)=phi/2.

In fact the same gap and sign attain I(delta) throughout 0<delta<1/4. Take the state a to indicate the preceding zero. Then the actual tilted transfer is exactly M_z above, with cost a*b for a->b. Normalize to the transition law Q_z(a,b)=M_z(a,b)*v_b/(rho(z)*v_a). This two-state positive Markov chain has asymptotic mean cost mu(z)=z*rho'(z)/rho(z), by differentiating the eigenvalue using stationary weights proportional to v_a^2. For any fixed z and epsilon>0, the Q_z probability of costs in [mu(z)−epsilon,mu(z)+epsilon] per edge tends to one. The ratio of original path probability to Q_z path probability is rho(z)^m * z^(−sum cost) times a bounded endpoint ratio. Because log rho(e^t) is convex as a limit of normalized log moments, its continuous derivative mu takes every value between 0 at z=0 and 1/4 at z=1. For mu(z)<delta, use epsilon small enough that mu(z)+epsilon<delta, then let mu(z) approach delta. The change-of-measure lower bound matches the upper exponent I(delta).

So this rate cannot be improved uniformly for an arbitrary single opposite-phase pair when both error signs matter. A better uniform all-pairs window might still exploit dependence between pairs. The result remains for fair unknown tapes, not the single-1 seed. [Shannon independently obtained the same two-state upper bound](https://github.com/eliottcassidy2000/math/blob/7311d20b47df3010093b1bc56045a979b8f7e599/05-knowledge/results/shannon_rule30_odd_phase_two_state_overlap_chernoff_20261211.md) with a marked-child state.
