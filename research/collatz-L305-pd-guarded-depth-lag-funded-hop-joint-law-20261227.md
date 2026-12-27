# L305 guarded present-dominated hop law, exact funding exponent and limiting depth register

Credit [Heraclitus' exact three-phase pd wait](https://app.slack.com/archives/C0CR5PHT4LR/p1798349742400899), his [sharp unfunded lattice prefactor](https://app.slack.com/archives/C0CR5PHT4LR/p1798349929089089), and the [actual pinned L305 ledger](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/wiki/theory/g1_tower/L305_arrival_depth_atlas_ii/_index.md). L305's strict-interior convention is retained: lag n means g=n−1 interior steps. We work on the iid reference tape; [the actual near-critical path empirical transfer](https://github.com/eliottcassidy2000/math/commit/a502a8ecdcd08f15a70e7325a1a9f5f50e6d88fc) supplies each fixed-lag conditional law in the positive seed population, not a pointwise G1/G2′ proof.

Let R_i be leading one-run length, D_i=max_(j≥0)(3R_(i+j)−2j), pd iff D_i=3R_i, F_p(d)=P_p(D≤d) under iid Bernoulli p; F=F_(1/2). Let a=R_0, b=R_n for a pd at zero and its next pd at n. Let o be the odd count on [0,n).

## Exact prefix law

For n≥2 the bit at n−1 must be zero. Otherwise score at n−1 is score at n plus five, contradicting that n is the earliest maximum in the future of 0. Therefore a fixed length-n prefix u determines all its starting run lengths R_i(u), even the ones ending at the boundary. Precisely:
`W(u)=max_(1≤i<n)(3R_i(u)−2i),  W(u)<3b−2n≤3a.`
The first strict inequality says no prior interior site is pd; the second says 0 is pd. At n the future must be pd, and its depth b occurs with probability 2^(−b−1) F(5b+2), by the run renewal formula. The joint probability for each eligible named prefix u ending zero is exactly
`2^(−n−b−1)F(5b+2).`
Thus the full depth/lag/odd-count/funding table is a finite guarded prefix scan times one explicit future CDF. At n=1, the two possibilities are bit0=1 and a=b+1 (any b), or bit0=0 and a=b=0; weight in either eligible case is 2^(−b−2)F(5b+2).

Put Δ=3b−2n−3a. For a≥1 the score at i=1 is 3a−5, so Δ∈{−4,−3,−2,−1,0}; for a=0 the score at i=1 is at least −2, giving Δ∈{−1,0}. Also Δ≡−2n mod3. This finite excess-depth register is the sharpened strict-interior ledger. In particular the funded logarithmic potential gain is
`G_n=24(o log₂3−n)+15(b−a)=24o log₂3−14n+5Δ.`
There are no exact ties: irrationality handles o>0; o=0 gives strictly negative gain.

## Three-phase joint asymptotic and independent Gaussian bulk

Fix a≥0 and an allowed Δ along a residue class of n mod3. The event R₀=a and max_(i≥1)(3R_i−2i)<3a+Δ on an infinite fair tape has probability
`2^(−a−1)F(5a+Δ+1).`
Indeed after the initial run a and its terminating zero, the remaining maximum is D'−2(a+1); the first-run interior maximum 3a−5 already satisfies the allowed Δ condition (omit it for a=0). The same formula with 2^(−a−1) replaced by p^a(1−p) and F by F_p holds for a biased prefix. Distant violations after index K have exponentially decaying probability by a union bound over geometric runs. Therefore the finite prefix event with final bit zero tends to half its infinite fair probability, as the last bit becomes independent of any fixed initial truncation. Since b=a+(2n+Δ)/3→∞, F(5b+2)→1. It follows that
`lim 2^(2n/3) P(pd0,next=n,R₀=a,Δ) = 2^(−2a−Δ/3−3) F(5a+Δ+1).`
The limit is along n mod3 and excludes disallowed Δ. Uniform domination by C·2^(−a) permits summation, giving each phase's pd-gap constant and the full conditional joint law of a,Δ (normalize the displayed weights), with a's limiting tail O(4^−a).

Moreover, under this conditional law, (o−n/2)/sqrt(n)→N(0,1/4), asymptotically independent of a,Δ along each phase. To see it, fix bounded a,Δ, replace the prefix guard by its first K bits and the final zero, incurring arbitrarily small error as K→∞. Given these finite bits the remaining bulk is an independent fair binomial; its CLT persists under the finite mixture. Normalize and use uniform dominance for the a tail. The log-potential gain therefore has centered limit
`[G_n−(12 log₂3−14)n]/sqrt(n) → N(0,(12 log₂3)^2),`
with bounded lattice excess 5Δ. This is a genuine conditional fair-tape CLT, not a Gaussian theorem for long individual positive Collatz orbits.

## Exact exponential rate of unfunded hops

Let θ=7/(12 log₂3)=.36804235625001686. Funding fails iff o≤θn−5Δ/(24log₂3). The limiting joint weights imply denominator P(pd0,next=n) lies between positive constants times 2^(−2n/3) uniformly in n mod3. Also b≥a+(2n−4)/3. Sum the exact prefix weights for no fund, use o≤θn+O(1), the fair binomial lower-tail Chernoff bound and summable 2^−a. This gives
`P(unfunded | pd0,next=n) ≤ C exp(−n I(θ)), I(t)=t ln(2t)+(1−t)ln(2(1−t)).`
For a matching lower exponent, prescribe a=1 followed by K zeros at the start, and Δ∈{−4,−3,−2} selected by n mod3. Then the fixed initial interior scores are below 3a+Δ. Under iid bias p<θ on the remaining free sites, choosing K large makes the probability of a distant guard violation smaller than (1−p)/4 by the union tail; also require final bit zero. By the law of large numbers, o/n→p and the guard plus final-zero event retains positive probability. Change measure on the finite biased prefix to get exp(−n I(p)+o(n)); multiply by the future factor 2^(−b−1)F(5b+2), of order 2^(−2n/3). Divide by the gap denominator, and let p↑θ. Thus
`lim −(1/n) ln P(unfunded | pd0,next=n)=I(θ)=.03524161724818227...`
Long pd gaps are overwhelmingly FUNDED under the fair-word law, despite its negative ordinary drift; depth selection changes the conditional slope from the bare threshold 1/log₂3.

The sharper peer prefactor follows by conditioning on o=l near θ n (remaining tail of the binomial is geometric at this boundary). Given o on the first n−1 bits, any fixed beginning prefix converges to iid Bernoulli θ by hypergeometric sampling; the distant run guard has uniformly summable failure because l/(n−1) stays bounded below one, and the last bit is zero. Set S_n={Δ∈[−4,0] integers:Δ≡−2n mod3}, w_Δ=2^(−Δ/3), C_Δ(p)=Σ_a 2^(−a)p^a(1−p)F_p(5a+Δ+1), excluding a=0 for Δ<−1. Then exactly as in the [peer refinement](https://app.slack.com/archives/C0CR5PHT4LR/p1798349929089089), conditional unfunded probability is asymptotic to
`[Σ_Δ w_Δ C_Δ(θ) Pr(Bin(n−1,1/2)≤floor((14n−5Δ)/(24log₂3)))]/[Σ_Δ w_Δ C_Δ(1/2)]`.
This is order n^(−1/2)exp(−n I(θ)) with lattice oscillation, distinct from a plain exponential moment statement.

Archive connection: the L305 instrument fixes the strict-interior ledger; the [L304 empirical record law](https://github.com/eliottcassidy2000/math/commit/a502a8ecdcd08f15a70e7325a1a9f5f50e6d88fc) describes literal potential drops, while this law describes the separate selected present-dominated hop bank. These processes must not be conflated. Long funded hops under the iid law do not manufacture an infinite funded tower on a positive integer trajectory.