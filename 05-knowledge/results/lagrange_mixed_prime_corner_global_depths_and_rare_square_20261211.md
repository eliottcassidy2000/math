# The mixed prime corner has global depth laws and a rare opposite square

Heraclitus's [global square-loss law](heraclitus_hard_prime_budget_global_square_loss_law_20261211.md) closes the repeated-failure tail for one hard budget. Under [two broad hard quotas](lagrange_broad_prime_quota_prefactor_and_contrast_20261211.md), both shores still have global depth laws. The opposite shore uses cheaper congruence marks, so a second opposite mark costs only 1/q conditional on the first. Nevertheless the unwanted high-q tail is summable in the limit: the first opposite mark is suppressed well *below* the broad band, and above it the state itself is sparse.

Keep beta>1 fixed, the exact broad corner E={F>=u,R>=u}, L=log z, and its stated strict arithmetic range z^b=o(log log X), b>2 exp(beta)/(e beta). Put I=(p-1)/ord_p(2), and let the two depth arrays, indexed by odd primes q, be

    A_q=max(0,v_q(I)-1),    B_q=max(0,v_q(p+1)-1).

They converge jointly in total variation under E to independent coordinates over q; at a given q the two labels are mutually exclusive. If f_q,r_q are the limiting tilted first-state probabilities, then for j>=1,

    Pr(A_q>=j)=f_q q^(-2j),     Pr(B_q>=j)=r_q q^(-j).

The entire array is asymptotically independent of the two Exp(1) overshoots (in TV of array subprobabilities at each fixed overshoot survival pair). Explicitly f_q,r_q are the F,R terms divided by the sum of all three terms:

    q^(2 exp(beta))/(q(q-1)),  q^exp(beta)/(q-1),  1-1/(q(q-1))-1/(q-1).

In particular, the probability both odd shores are squarefree tends to product_q (1-f_q/q²-r_q/q).

There is a finer, vanishing-probability band. Fix 0<gamma<1. Let N count primes q>=z^gamma with q² dividing p+1. Then

    Pr(N>=1 | E) ~ (1/L) integral_0^infty p_R(x) dx/x,

where p_R(x) is Riemann's broad opposite profile. Given N>=1, N=1 with probability tending to one and the unique prime divided by z has density proportional to p_R(x)/x. The microscopic overshoots remain two independent exponentials, independent of the prime address. At beta=2 the integral is pi/(3 sqrt(3)): put y=x/A^(1/4), where the balanced profile has B0/sqrt(A)=1, and then t=y². The integral is half of integral_0^infty dt/(1+t+t²). This concerns repeated marks, not the possible first-power hidden maximum.

## Pinned transfer and matching microscopic bounds

For coprime odd d_F,d_R, now permitting arbitrary powers, the mixed field calculation remains valid: the local probability of d_F|I and d_R|p+1 is 1/(d_F phi(d_F d_R)) in the small-modulus model. In Q(zeta_(8 d_F d_R),2^(1/d_F)), the valuation of 2 in the cyclotomic base is a power of two, so it is coprime to odd d_F and gives the required radical degree. The desired restrictions specify a central singleton, exactly as in the squarefree calculation. The discriminant and Siegel estimates stay uniform in the original log-power range. Thus a depth pin q^a, a>=2, changes the tilted local mass by the factors q^(-2(a-1)) for F and q^(-(a-1)) for R relative to its first-state probability.

For either one or two square pins at distinct primes q<=H0=(log X)^(1/1000), put the pins outside the typed divisor expansion and omit their primes from the variable divisors. For variable combined modulus <=H0, all combined moduli with the pins are <=H0^5; small mixed power fields still apply. In the medium range the unique eligibility progression retains a factor O(product q^-2) in its absolute error. In the high range the same one-large-shore Rankin argument as for the broad corner has an exponential-in-log-X saving, enough to absorb this product even if the incidence estimate drops an opposite-shore pin. The pinned score factors are z^O(1), since the weight maximum is O(L). Thus the compact-frequency error in the arithmetic tilted subprobability is O_N(z^-N product q^-2) for every fixed N, uniformly over these pins. Fixed powers at finitely many primes work by the same argument, absorbing their constant moduli into the cutoff.

For the model, removing one or two prime factors leaves the characteristic damping uniform: a positive fraction of the two compact alias-pair bands survives. Its pinned characteristic function is the conditional characteristic function multiplied by the tilted model pin mass M. A translated squared-sinc majorant in both coordinates gives a pinned unit-box upper bound C M/(zL) plus the arithmetic error above. Undo the tilt by summing the exponentially weighted boxes and divide by the unpinned sharp corner. This bounds any one- or two-pin conditional mass by C M+O_N(z^-N product q^-2). Moreover on a fixed compact q/z-band the pinned local limit has the same leading constant as the unpinned one, uniformly in that band: removing finitely many factors and translating by O(L) changes the centered score by o(sqrt(zL)). For the relative statement on such a band, M for an R square is comparable to 1/q, so the absolute error is harmless. The Gaussian-scale change also vanishes for fixed q pins and fixed depth. At any fixed microscopic overshoot survival pair, the weighted quadrant integral is multiplied by the same exponential factors, giving the asserted independence.

All q>H0 with either shore squareful have unconditional relative prime probability O(1/H0)+O(X^-1/4 log X), by Brun–Titchmarsh through X^1/4 and elementary progression counting above it. Dividing by exp(-O(z)) still leaves an error smaller than every inverse power of z, since b>2. Below H0, F square pin masses are bounded by 1/q². This leaves only the once-cheaper R square pin.

## The opposite-shore estimate and the rare address law

Write r_(q,z) for the exact tilted first R-probability in the model. Its square pin mass is r_(q,z)/q. Fix gamma in (0,1) and let j=log q/L. For q<=z^gamma, compare R directly with F: the log F/R odds equal

    j L (exp(beta(1-j))-1) + O(1),

uniformly in q, by the exact saddle expansion and the bounded finite-j score coefficient (j exp(-beta j) is bounded on the positive axis). Thus r_(q,z) << q^-delta for some delta>0 on that range. For z^gamma<=q<=z the same comparison gives r_(q,z) << (q/z)^eta: exp(beta(1-j))-1 >= beta(1-j) and j>=gamma. For q>=z, compare R with empty, whose untilted probability is bounded below; the inequality j(1-exp(-beta(j-1)))>=c(j-1) gives r_(q,z) << (q/z)^(-eta) with a suitably smaller eta>0. The constants depend on the fixed beta and gamma. Summing in dyadic x-bands using standard prime upper bounds, with log q>=gamma L, gives

    sum_(q>=z^gamma) r_(q,z)/q = O(1/L).

Furthermore the part outside any compact x=q/z band is at most O((a^eta+b^(-eta))/L) for x outside [a,b] with a<=1<=b. The small-q estimate gives uniform tail tightness for the whole R square array. Fixed depths and finite differences now prove the stated joint TV limit, combining this with F tightness and the q>H0 bound.

For the finer law, sum the uniformly sharp one-square LLT on a compact x-band. There the model profile converges uniformly and PNT gives, after multiplication by L, integral p_R(x) dx/x. The compact-band tail bound above and the uniform conditional pin upper bounds exhaust the whole range q>=z^gamma. The two-square bound gives factorial moment O(L^-2) for q<=H0; the chance of any higher q is negligible even relative to 1/L. Thus a rare hit has exactly one observed prime with high conditional probability. The same compact calculation with fixed microscopic excess thresholds gives the joint Exp pair and address law. No growing-beta or beta-to-one uniformity is claimed.
