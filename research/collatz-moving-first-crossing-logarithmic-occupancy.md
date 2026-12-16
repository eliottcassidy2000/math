# A moving first-crossing barrier improves Collatz interval occupancy

**PROVED, conditional only on an orbit being nonrepeating.** On either signed shortcut rail, every height interval of length X contains at most

    O(X^H log log X / (log X)^gamma),
    alpha = log_3 2, H = H_2(alpha) = 0.949955527…,
    lambda = log(alpha/(1-alpha))/log 3 = 0.488077132…,
    gamma = 3/2 - lambda/H = 0.986210545….

Constants are uniform in the interval location, orbit start and sign. This improves the log exponent 1/2 without changing H. It does not rule out an escaping orbit.

## Inheritance and the collision repair

[Shannon's prefix ballot count](collatz-individual-orbit-power-sparsity-from-parity-survival.md) saves a full log in exceptional words, but firing at different times can send several starts to one target. [Hadamard's interval-capacity recursion](collatz-recursive-occupancy-entropy-threshold.md) charges an injectively mapped cohort against the same orbit on a shorter interval. Combine both: allow all collision multiplicity, but move the barrier logarithmically to pay for it. The additional ingredient for *translated* intervals is that the first-cross overshoot determines the odd count exactly at each crossing time.

## 1. Tilted prefix count

For a length-k parity word let S_j= o_j log 3 - j log 2. Call it exceptional if S_j > -B for all 1 <= j <= k, with B>=0. Give each symbol odd probability alpha and even probability 1-alpha, independently, for counting words only. This is a centered finite-variance walk. Exact probability of a word is

    2^(-H k) exp(lambda S_k).

Partition the possible endpoint S_k >= -B into fixed-width bands starting at -B. By [Aïdékon–Shi, Lemma A.1](https://arxiv.org/pdf/1006.1266#page=9), the probability of staying above -B and ending in band t>=0 is O((1+B)(1+t)k^(-3/2)); take the band width to be their fixed C_0 and drop the minima in the lemma. Converting back to number of words multiplies band t by at most 2^(Hk) exp(lambda B - lambda C_0 t). The exponentially weighted band sum converges. Hence the exceptional words number at most

    C 2^(Hk) (1+B) exp(lambda B) k^(-3/2).

Each word specifies one starting class modulo 2^k, by the usual parity-cylinder bijection (equivalently, appending one symbol selects one of the two lifts, since the affine numerator slope is an odd power of 3). For k=floor(log_2 X), each class accounts for at most three starts in a closed interval of length X.

## 2. Move the first-crossing barrier

Fix a nonrepeating orbit. Let G(X) be the supremum of its occupancy over intervals of length X. For the nonexceptional words, group by their *first* crossing time j<=k when S_j<=-B. The crossing must be even, so

    -B-log 2 < S_j <= -B.

At a fixed j, possible values of S_j are spaced by log 3, wider than the whole overshoot interval. Thus o_j is fixed across the cohort, and its common slope A=exp(S_j) is at most exp(-B). The integer iterates are affine in their starting heights with this slope and possibly different additive carries. The absolute carry is at most (3/2)^(o_j)-1: moving all odd symbols to the right maximizes the absolute contribution of the unit additions, on either rail. Since o_j <= alpha j, this is O(X^(1-alpha)). For a fixed sign the carries all have the same sign. Each cohort from an interval of length X therefore lands in an interval of length at most exp(-B)X+X^(1-alpha), no matter how far the initial interval is translated. T^j is injective on this orbit, since it is nonrepeating. Nothing assumes injectivity across *different* j.

Choose B=(log k+c)/H for a sufficiently large absolute constant c. For large X the target length is at most Y=2 exp(-B) X, since X^(1-alpha)=o(exp(-B)X). Bounding every one of the k cohorts separately gives

    G(X) <= k G(Y) + O(X^H (1+B) exp(lambda B) k^(-3/2)).

For g(X)=X^H log log X/(log X)^gamma, the error is O(g(X)). Also k(Y/X)^H=2^H exp(-c), and log Y / log X -> 1. Choose c so that k g(Y)/g(X)<1/2 for all large X. Induct on the integer ceiling of the length, rounding Y up if needed; Y=o(X), the ratio still stays below 1/2, and the elementary bound G(X)<=X+1 absorbs the finite base region uniformly. This proves the claim.

## 3. Consequence for escape

The reciprocal sum of distinct heights is uniformly finite by dyadic summation of the occupancy bound. For a fixed orbit n_j, the ratio n_j/A_j (A_j=3^(o_j)/2^j) is bounded above and below by positive constants: it is a product of odd-step factors 1+s/(3n_j), whose logarithms are absolutely summable. Thus for any fixed c'<gamma/H=1.038164… the multiplier exceeds

    j^(1/H) (log j)^(c')

at density-one times. Indeed, among times j<=J beyond a fixed initial segment, the opposite inequality puts their heights below C J^(1/H)(log J)^(c'); occupancy there is O(J(log J)^(Hc'-gamma)log log J)=o(J). This is an escape constraint on one hypothetical nonrepeating orbit, not a density claim about its possible initial values and not convergence.
