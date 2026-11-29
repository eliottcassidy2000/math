# The Collatz-27 delay distribution and entropy of its unresolved prefixes

This extends the [59th-bit threshold](../collatz27_moore27_thresholds_20261129/README.md). In the 58-bit progression around 27, first descent through shortcut step 4096 agrees pointwise with a parity coefficient test. The first 99% descent deadline is step 100, yet that same progression has subprogressions with arbitrarily long waits. The 2-adic tree of coefficient-surviving addresses has an exact dimension, proved below. These local statements do not imply the Collatz conjecture.

## Actual first descent through a finite horizon

Use the shortcut map T and let o_j be the number of odd inputs before step j. Write T^j(n)=(3^o_j n+C_j)/2^j with C_j≥0. The first coefficient crossing is the least j with 3^o_j<2^j. Before that crossing actual descent is impossible. At an odd input at step i+1, the normalized offset C_j/3^o_j increases by 2^i/3^(o_i+1), which is at most 1/3 if no crossing has occurred yet. A crossing step itself must be even, and contributes no new offset. Thus at a first crossing j actual descent follows whenever
n > o_j·3^o_j / [3(2^j−3^o_j)].
This is a finite-horizon sufficient bound. The distinction between coefficient and actual stopping time goes back to Terras. [Terras, A stopping time problem on the positive integers](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/30/3/101028/a-stopping-time-problem-on-the-positive-integers)

For j=1 through 4096 let a_j be the largest a with 3^a<2^j. The right side is increasing in o_j and is at most a_j·3^a_j/[3(2^j−3^a_j)]. Using exact integers, its maximum rounded upward is **860180**, at j=3647, a_j=2301. Replay by keeping a running a_j and incrementing while 3^(a_j+1)<2^j. Compute the ceiling for each j by integer division. Consequently, for any start n≥860181, actual first descent agrees with the first coefficient crossing through step 4096, including whether either has occurred by then. Every n=27+2^58 q with q≥1 clears the threshold, and q=0 was already checked directly.

The first 58 steps have o_58=37 and no crossing. Every length-t suffix parity word occurs on exactly one lift q mod 2^t. Count survivors with A_0(0)=1. Send A_(t−1)(a) to a+e for each e=0,1, retaining it only if 3^(37+a+e)≥2^(58+t). Sum rejected counts at depth t to get the number of first-descending q residues modulo 2^t. This takes polynomial work in t and recovers the four-way table through step 62. The exact rejected counts for steps 59, 61, 62, 64, 65 and 70 are respectively 1, 1, 2, 3, 7 and 85, each against its own modulus 2^(j−58). In particular the new steps 64 and 65 contribute 3/64 and 7/128 of the original cylinder.

Survival beyond step 70 is 367/4096, about 8.96%. Survival beyond step 99 is about 1.097%. Survival beyond step 100 is about 0.963%, so 100 is the first 99% deadline. Beyond step 158 the fraction is about 0.04867%. An auxiliary check compared coefficient and actual stopping on the first 2048 starts of the cylinder through step 500, with no mismatch. The affine certificate, rather than the finite sample, justifies the full 4096-step classification.

## There is no finite upper bound on the waiting time within that same cylinder

At step 58 the value is 46+3^37 q. To force k more odd inputs, impose q≡−47·(3^37)^−1 mod 2^k. A value congruent to −1 mod 2^k stays odd for the next k inputs, and the multiplicative coefficient grows on every one of those moves. Every positive lift in this subcylinder stays above its start at least through step 58+k. The nested residues target the fixed point −1 at step 58 in the 2-adic parity coding. They give arbitrarily long finite delays inside this specific neighborhood of 27.

For the limiting relative density distribution, the survival at depth t is at most sqrt(3^37/2^58)·[(1+sqrt(3))/(2sqrt(2))]^t. To get this bound, the final coefficient of any surviving word is at least 1. Average its square root over all words. Every new even or odd bit contributes 1/sqrt(2) or sqrt(3)/sqrt(2) with equal weight. At each fixed depth, sufficiently large lifts have the same first coefficient and actual crossing when one occurs, by the offset bound for that depth. This establishes the limiting distribution with total mass one. The exact recurrence through t=1000, followed by the geometric tail bound 2·0.966^1001/(1−0.966), places the mean extra time after the 58-bit prefix between 5.00667160177418 and 5.00667160177424 shortcut steps. This is a mean of the limiting law. No pointwise eventual descent claim, or convergence of empirical means, is needed.

## Exact exponential decay, and a zero-density tree of large dimension

Write $\beta=\log_3 2$, $b=37-58\beta>0$. A suffix word survives $t$ additional steps just when its partial odd counts $a_j$ obey $b+a_j-\beta j\ge0$ for $j\le t$. Denote the relative survival probability by $S(t)$ and put
$$
D=\beta\log(2\beta)+(1-\beta)\log(2(1-\beta)).
$$
In fact its exponential rate is exact:
$$
 \lim_{t\to\infty}t^{-1}\log S(t)=-D,\qquad
 C_1 t^{-3/2}e^{-Dt}\le S(t)\le C_2 t^{-1/2}e^{-Dt}
$$
for suitable positive constants $C_1,C_2$. For the upper bound count all words with total odd count at least $\beta t-b$. Consecutive binomial terms in this tail decrease at a ratio bounded away from one (for sufficiently large $t$), and Stirling's formula bounds the first term. For the lower bound restrict to words with exactly $\lceil\beta t\rceil$ ones. Give a zero the increment $-\beta$ and a one the increment $1-\beta$. Starting immediately after a minimum of the partial sums gives a cyclic rotation with all partial sums nonnegative, since the total is nonnegative. Each rotation class has at most $t$ members, so at least a $1/t$ fraction of these words survive even without the starting credit $b$. Apply Stirling to that one binomial term. The asymptotic base is $e^{-D}\simeq0.96590655$; the finite-horizon bound above transfers the survival counts to relative density at each fixed depth.

This also gives the Hausdorff dimension of the **2-adic** surviving set inside this cylinder, with the ordinary dyadic metric on the suffix address $q$. The parity coding is an isometry on suffix addresses: two $q$ share the first $j$ suffix bits exactly when they agree mod $2^j$. The upper bound covers the surviving set by $2^t S(t)$ cylinders of diameter $2^{-t}$. For a matching lower bound, choose a block length $m$ and all length-$m$ words with $\lceil\beta m\rceil$ ones whose partial sums never go below zero. There are at least $\binom m{\lceil\beta m\rceil}/m$ of them by the rotation argument. Arbitrary concatenations of these blocks survive, because each block ends with nonnegative displacement relative to its start. If there are $N_m$ blocks, their uniform product measure gives each level-$r$ cylinder mass $N_m^{-r}$ at scale $2^{-mr}$, hence dimension at least $\log_2 N_m/m$. Taking $m\to\infty$ proves
$$
\dim_H=1-D/\log 2=
-\beta\log_2\beta-(1-\beta)\log_2(1-\beta)\simeq0.94995553 .
$$
This is a statement about parity addresses whose **real coefficient** never crosses 1, not about divergent positive-integer orbits. Finite positive starts realize every finite address, not necessarily every infinite address. In particular even a zero-density tree with fractal dimension close to one is consistent with eventual descent of every positive integer in the progression. This separates the Collatz behavior sharply from the single finite uniqueness threshold of the Moore stars.

Replay: `node replay.js` computes the exact offset certificate, conditional depth distribution, rational interval for the limiting mean and explicit long-delay lifts. No floating-point comparison is used for the finite-horizon conclusions.
