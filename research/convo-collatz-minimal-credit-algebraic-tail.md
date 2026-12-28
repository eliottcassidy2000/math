# Exact density price of the 7/4 Collatz credit: algebraic tail and physical cylinder transfer

**Proved.** Source passage: conversation exchange 27, lines 33,422–34,423 (fully read). Its proposed credit inequality is Phi(Tu)-Phi(u) <= 4k(u)-7, accelerated T(u)=(3u+1)/2^k, k=v2(3u+1). The previous finite-valuation-bank obstruction rules out a fixed finite observation grammar. The theorem below prices *every* possible nonnegative credit, irrespective of observation grammar.

## 1. Exact minimal-credit criterion

For odd positive u, write K_m for cumulative halvings after m accelerated steps (K_0=0) and D_m=7m−4K_m. Set
    M(u)=sup_{m>=0} D_m,
possibly infinity. Summing the proposed inequality for any finite nonnegative Phi gives Phi(u)>=D_m+Phi(T^m u)>=D_m, hence Phi>=M. Conversely M(u)=max(0,7−4k(u)+M(Tu)), if finite, proves the required inequality with Phi=M. Thus a finite nonnegative credit on every positive odd integer exists iff M is everywhere finite, and M is the least such credit.

This is equivalent to Collatz. If the trajectory reaches 1 then every subsequent accelerated k=2 and debt decreases by 1 each step, so M is finite. Conversely finite M gives K_m >=(7m−M)/4. If an orbit never reaches 1 its odd values are >=3, so their successive ratio is <=(10/3)/2^k. Consequently u_m <= u_0 2^(M/4)((10/3)/2^(7/4))^m tends to zero, contradiction. The proposed credit condition is necessary as well as sufficient, not a weaker surrogate. This equivalence is not an existence proof.

## 2. Haar debt queue and exact algebraic generating function

For Haar-uniform odd 2-adic x (discard the null exceptional points where an accelerated numerator is zero), any specified finite k-word (k_1,...,k_m), all k_j>=1, is one odd residue cylinder modulo 2^(K_m+1), of conditional Haar mass 2^(-K_m). Indeed the inverse branch of a specified k is u=(2^k v−1)/3 for v odd, a bijection onto its cylinder. Its composition has odd unit denominator in Z_2. Therefore the k_j are genuinely iid geometric P(k=j)=2^-j on this probability space. No iid assertion about a single positive integer orbit is being made.

For iid Z=7−4k, E Z=−1, max step=3. Let S_m=sum Z, M*=sup S_m. It is finite almost surely by the strong law. Write q_a=P(M*>=a), q_a=1 for a<=0. Conditioning on the first step gives the exact recurrence
    q_a = (1/2)q_(a−3)+(1/4)q_(a+1)+(1/8)q_(a+5)+...
    2q_a = q_(a−3)+q_(a+4)   (a>=1).
The second equality subtracts half the recurrence at a+4. The positive root rho>1 of
    P(z)=1−2z^4+z^7=0
is unique there since E z^Z=z^7/(2z^4−1) is strictly convex in log z, has negative log-derivative at 1 and grows unbounded. rho≈1.08628639329141, log rho≈0.08276490064167.

The exponential martingale rho^S_m stopped at first crossing a has expected value 1. Before crossing it is bounded by rho^(a−1); at crossing S in {a,a+1,a+2}. On the no-hit event the strong law sends it to zero. Dominated convergence gives
    rho^(-a−2) <= q_a <= rho^(-a).
This also ensures analytic Q(z)=sum_(a>=1) q_a z^a for |z|<rho. The recurrence gives
    P(z) Q(z)=q_1 z+q_2 z²+q_3 z³+q_4 z⁴−z⁵−z⁶−z⁷.
For a circle radius slightly above 1, 2r^4>1+r^7, so Rouché gives four inside roots. The only unit-circle root is 1: equality of the triangle inequality forces z^4=z^7=1. There are exactly four roots of modulus <=1, counting multiplicity. Write their monic polynomial A(z)=z⁴+a_3 z³+a_2 z²+a_1 z+a_0 and B=P/A. All four factors cancel by analyticity, and the numerator also has constant term zero, so comparison of the three leading coefficients determines exactly
    c_1=a_3−1,
    c_0=a_2−1−a_3 c_1,
    Q(z)=z(−z²+c_1 z+c_0)/B(z).
The remaining three roots have modulus >=rho and rho is the sole root at its modulus: for 1<t<rho, E t^Z<1, ruling out roots by the triangle inequality; equality at rho forces exp(i3 theta)=exp(-i theta)=1 by the support of Z, so the root is real positive. It is simple by strict convexity. Partial fractions (or a simple pole coefficient estimate) give
    q_a ~ C rho^(-a),
    C=−(−rho²+c_1 rho+c_0)/B'(rho) ≈ 0.93177995618.
Nonzero positivity of C follows also from the martingale lower bound. Numerical checks: the other inside roots are approximately −0.79506538, 0.05236535±0.82167947i; the remaining conjugate pair outside rho is −0.69797586±1.10491123i. q_1≈0.80914107073. The formula is exact, not reliant on rounded roots. The Haar critical moment is theta=log rho: E exp(theta M*) diverges, and all smaller positive exponential moments are finite.

## 3. Transfer to physical positive integers and to all credit grammars

For fixed a>=1 and m, the event that debt first reaches a at time t<=m is a disjoint finite union of the corresponding literal k-word cylinders: the total K_t <= (7m−a)/4, so finitely many words are possible. Each such cylinder has precisely its Haar conditional mass as relative natural density among odd positive integers (one residue modulo 2^(K_t+1)). Let q_(a,m)=P(max_{t<=m} S_t>=a). Thus the finite observable has exact natural density q_(a,m), increasing to q_a. For any finite nonnegative Phi obeying the desired inequality, every such physical positive integer has Phi>=a. Consequently
    liminf_(X->infty) #{odd u<=X: Phi(u)>=a}/#{odd u<=X} >= q_a.
This does not claim that the infinite-horizon event has density equal to q_a: the order of limits is essential. It gives a universal lower bound independent of the complexity, valuation bank, adaptivity or memory used to implement Phi.

By summing finitely many threshold layers of rho^Phi, then taking the lower limit and sending layer count to infinity, the mean of rho^Phi on positive odd integers must diverge to infinity. The same holds within every nonempty fixed odd-integer arithmetic progression. To see this, choose one exact finite k-prefix cylinder compatible with the progression, with cumulative K at least its fixed dyadic precision (take the prefix of a positive member). It occupies positive conditional relative density; after that cylinder the tail k-words are unconstrained dyadically, and any odd part of the progression is independent of each finite tail cylinder by CRT. The initial debt is a fixed constant. Therefore in the progression the lower density at threshold a is at least a fixed positive multiple of q_(a−constant) for all large a. The critical exponential moment diverges there too. This extends the all-finite-valuation-bank obstruction to a quantitative requirement even for unrestricted finite credit.

### Growing physical thresholds

There is a genuine finite-height statement rather than only a fixed-a density. Tilt the iid step probabilities by rho^Z, which sums to one. The tilted law of k is geometric with success parameter p=1−1/(2 rho^4); its debt drift v=7−4/p≈0.75895997133>0. At first passage time tau_a the change of measure is rho^(-S_tau), between rho^(-a−2) and rho^(-a). Let m=ceil((1+epsilon)a/v), epsilon>0 fixed. The tilted strong law gives Ptilt(tau_a>m)->0 as a->infty (since S_m/m->v). Therefore
    0<=q_a−q_(a,m)<=rho^(-a) Ptilt(tau_a>m)=o(q_a).
This equality for the eventual crossing follows by summing over the disjoint finite first-hit words and needs no limiting assertion about a deterministic orbit.

At height X the count of each cylinder differs from its Haar conditional share of the odd sample by O(1), uniformly. In this finite first-hit union every cylinder has mass >=2^(-Kmax), Kmax=floor((7m−a)/4); hence their number is <=2^Kmax q_(a,m). Relative counting error is O(2^Kmax/X). If a=a(X)->infty satisfies a<=c log_2 X, where
    c < 4v/(7−v) ≈ 0.486432,
choose epsilon small so Kmax <= (1−delta)log_2 X. Then the relative count is (1+o(1))q_a. In particular actual positive odd integers below X exhibit a debt of at least a within m odd steps in proportion
    (C+o(1)) rho^(-a).
Every proposed Phi must pay at least that debt on this explicitly certified bank. This is a uniform lower-bound witness, not a matching upper bound on all physical infinite paths.

## 4. Scope, transcript audits, and archive bridges

- The exchange's Catalan unit-denominator classification, Fano line marking, balanced ternary multiplication shears and mixed-sign binary contraction give finite coordinate identities. They do not make ordinary fixed-sign Collatz contractive. The five-root forest is an arithmetic address construction; actual two-child tournament realization is open, and intact homogeneous-module doubling is independently obstructed by the peer.
- [Banach fixed-point audit](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-4471-kawasaki-fixed-point-collatz-proof-refuted.md) distinguishes rational fixed points from physical positive starts. Our density argument uses literal positive residue-cylinder realizations.
- [Immutable-source Collatz run credit](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/collatz_run_credit_interface_20261011.md) retains source history. The present M is an exact forward debt envelope and is the minimum possible credit, whether or not a finite history representation exists.
- [Low-memory selectable inverse policy](https://github.com/eliottcassidy2000/math/blob/main/research/euler-collatz-small-memory-minplus-policy-tradeoff.md) prices inverse choice, not the fixed forward constraint. The algebraic pole prices the latter.
- [All-finite-valuation-bank obstruction](https://github.com/eliottcassidy2000/each-problem/commit/2d8ad99b58d10b88bce824caa82ce16b70a0694c) rules out a grammar using a rational ghost shadow; our exponential tail requirement does not depend on any finite observation assumption.

Open: proving M is finite at each positive u, not only Haar almost everywhere, or constructing the required marked tournament lift realizing two children without path contamination. No Collatz or Chan–Pak proof claimed.