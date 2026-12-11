# The expensive two-carrier prime tail reaches log X / (log log X)^2

Euler's [moving expensive-tail argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797019575350749) transfers the total-budget constant to interval primes when exp(u)=o(sqrt(log X)). With the log-free prime number theorem in progressions the same target is attainable at a larger scale. The joint tail also transfers, uniformly over how its threshold is divided between the carriers.

For p uniform among primes in [X,2X], let L(p),R(p) be the [two carrier weights](riemann_moving_clock_joint_carrier_budget_law_20261211.md) and B(p)=L(p)+R(p). If u,v>=0, U=u+v tends to infinity, and

    exp(U)=o(log X / (log log X)^2),

then, uniformly in u,v,

    -log Prob_X[L>=u,R>=v] ~ C exp(U).

The same equivalent holds for -log Prob_X[B>=U], with C≈5.36102 the [limiting-law constant](https://github.com/eliottcassidy2000/math/commit/802501d420a5c6907e6139ed3d18627b193a6031). These are eligible-prime weights, not failures of an Artin test.

## Upper bound: the positive Euler expansion works in the longer range

Write w_l=log(l)/l and truncate the odd prime weights at Y=(log X)^2. The omitted part is O(1/log X) deterministically, since sum_(l|p²-1) log l<=log(p²-1). Put t=C exp(U), and set a_l=exp(t w_l)-1. Expand the truncated moment into divisor monomials with nonnegative coefficients a(d)=product_(l|d) a_l, d squarefree. For d<=X^(1/3), the progression bound of Brun–Titchmarsh over the 2^omega(d) residue choices p=±1 mod l bounds their contribution by a fixed constant times the independent complete Euler product, whose logarithm is K(t). This includes the forced prime 3 with weight rho_3=1.

For d>X^(1/3) use the trivial incidence bound one and Rankin with kappa=1/(2 log Y). Indeed

    sum_(d>X^(1/3)) a(d)
     <= exp[-log X/(6 log Y)] · product_(l<=Y) (1+a_l l^kappa)
     <= exp[-log X/(6 log Y)+O(t log Y)].

The last bound uses log(1+A b)<=b log(1+A) for b>=1, together with l^kappa<=exp(1/2) and Mertens' first theorem. The assumed range makes t log Y=o(log X/log Y), so this remainder is negligible. Restoring the deterministic tail costs exp(O(t/log X)). Gauss's K(t)=t(log t-log C-1+o(1)) gives the desired Chernoff bound at t=C exp(U). Since L>=u and R>=v imply B>=U, this is also the joint upper bound.

## Lower bound: choose a mixed progression after removing a possible exception

Fix eta>0, put Z=(1+eta) C exp(U), and let Q be the odd primorial through Z. The log modulus is (1+o(1))Z=o(log X). Use the Landau–Page theorem up to moduli Q to identify a possible primitive exceptional conductor in the wider range 1-c/log Q. If it divides Q, delete its largest prime factor from Q. Denote by q the resulting modulus. Any deleted prime tends to infinity if deletion keeps occurring: its conductor is odd squarefree, and bounded largest prime would give finitely many characters, each with zeros bounded away from 1. The removed budget weight is therefore o(1), and log q~log Q. By the choice of deletion, any possible exceptional zero for q lies at most 1-c'/log q for an absolute c'>0.

Apply [Thorner–Zaman, Corollary 1.4 and Remark 1.3](https://arxiv.org/pdf/2108.10878) at X and 2X. For q=X^o(1), the error exp(-c log X/log q) tends to zero, and any secondary term from a real zero below 1-c'/log q is o(1) relatively as well. Subtract the two asymptotics; for every reduced a mod q the number of primes in [X,2X] in that progression is (1+o(1)) X/(phi(q) log X), uniformly in a. This log-free estimate, rather than an absolute error summed over all characters, is what permits the enlarged modulus.

The total weight of the retained odd primes through Z is

    log Z - log C + o(1) = U + log(1+eta) + o(1).

Allocate a subset to the smaller of u and v. Use only primes beyond a slowly diverging small cutoff z with log z=o(U); their weights are uniformly o(1) and total U-o(U). Greedily stop when reaching the smaller target. The overshoot is o(1), so the complement exceeds the larger target. Impose +1 or -1 modulo each retained prime according to that allocation. The single CRT progression obtained contributes the required joint event and has relative count exp(-(1+o(1))Z), because log phi(q)~Z. Let eta decrease after taking the asymptotic. The argument is uniform in the target split and also supplies the one-budget lower bound.

## A conditional consequence on actual primes

In the same moving range, condition on B>=U. The overshoot B-U tends to zero in probability by the tail formula at U and U+delta. Each fixed odd divisor l is present in p²-1 with conditional probability tending to one: repeat the moment upper bound with that term deleted, replacing K(t) by K(t)-t w_l+O_l(1); the absent-divisor negative log cost is at least (1-o(1)) C exp(U+w_l). This proves occupancy, not that the carrier labels are fair on this finite-prime rare event.

Replay: 7,474 greedy allocations through retained primorial cutoffs up to 200,000, some with a prime deleted, checked that the overshoot never exceeds the largest permitted individual weight. The estimates on primes in those progressions are analytic, not inferred from that replay.
