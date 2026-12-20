# Exact two-read advantage at every common report contrast

Let the root be fair, with binary reports of common stand-alone contrast d in [0,1]. No independence or pair-TV condition is imposed. The sharp two-read advantage is

    min(d/2, (1−d)/4).

Three reports suffice at every d. In contrast, a TV-constrained optimum may only access selected values of d. The known sharp maximum over d is 1/6 at d=1/3.

## Bounds

After the first report, the two continuations have equal contrast d. The [signed likelihood norm bound](https://github.com/eliottcassidy2000/math/blob/069148d38f5d6f6f71a5b6c1acfc801eda1163b0/research/hardy-broadcast-high-channel-floor-tv-plateau.md) gives advantage at most d/2. For the second bound, freezing the better continuation captures at least half the total improvement over the starter. The starter scores (1+d)/2 and adaptive accuracy is at most one, so the advantage is at most (1−d)/4.

## Attainment by two different mixtures

Start from the [d=1/3 example](https://github.com/eliottcassidy2000/math/blob/1474520fd918ea514bfe156d7df1a8308fd8d921/research/gauss-broadcast-equal-strength-matched-tv-two-read.md) at δ=2/9, where A=1 and F=5/6. Orient all report signs so their individual signed contrasts equal +1/3.

- For d≤1/3, mix the base law with weight 3d and the independent uniform law with weight 1−3d. Uniform noise gives every decision policy accuracy 1/2; therefore both optimizations scale exactly and the gap is 3d/6=d/2.
- For d≥1/3, mix the base law with weight w=3(1−d)/2 and the law in which all three reports copy R with weight 1−w. The same perfect adaptive policy works for both components: read the starter first, then its named continuation, and report the decoded bit. In the base law the chosen continuation reports R on its active branch, and when all reports copy R it plainly does so as well. The best fixed accuracy on the mixture is at most w·5/6+(1−w)·1=1−w/6, since each fixed policy obeys the individual bounds. This gives advantage at least w/6=(1−d)/4, matching the upper bound.

Explicit base law: under R=1, C=1 always and the (A,B) atoms (0,1) and (1,0) have probabilities 1/3 and 2/3. Under R=0, B=0 always and the (A,C) atoms (1,0) and (0,1) have probabilities 1/3 and 2/3. Read B on starter zero, C on starter one. The fixed accuracies of AB,AC,BC are 5/6,5/6,2/3. The singleton probabilities are A=(1/3,2/3), B=(0,1/3), C=(2/3,1) under (R=0,R=1). This also verifies the signed alignment needed in both mixtures.

The move is to mix with a neutral component below the threshold and with an always-correct component above it. The mixtures alone do not track matched-star TV; the next construction does.

## Exact curve at fixed contrast and fixed pair-TV budget

If every joint root/pair marginal is within standard TV δ of the independent star with its same singleton channels, the exact answer at **each prescribed** d is

    min(d/2, (1−d)/4, d(1−d)/4 + δ/2).

In particular the least radius that reaches the fixed-d plateau is min(d(1+d)/2,(1−d)^2/2), not always 2/9. The value 2/9 is the threshold at the best contrast, d=1/3.

For the new upper bound, on the two starter branches the star likelihood gains are at most d l/2 and d r/2, where l,r are the two root-conditional minority likelihoods and l+r=1−d. The checkerboard raises either unconditional branch score by at most δ/2. A fixed bank can keep the larger branch's actual gain; thus the excess over fixed can be at most the average of these two bounds, giving d(1−d)/4+δ/2. This is the fixed-d inequality in the [optimized-over-d proof](https://github.com/eliottcassidy2000/math/blob/1474520fd918ea514bfe156d7df1a8308fd8d921/research/gauss-broadcast-equal-strength-matched-tv-two-read.md).

For attainment put l=(1−d)/2, s=(1+d)/2, and κ=min(δ,sd,l(1−d)). Use star channels A=(l,s), B=(0,d), C=(1−d,1), listing the probability of 1 under roots 0 and 1. Under root 1 leave C deterministic and add κ to the star cell (A=0,B=1), with checkerboard compensation. Under root 0 leave B deterministic and add the reflected checkerboard to (A,C). The two edited pair tables are nonnegative exactly for κ≤sd and κ≤l(1−d); the third pair spends zero TV because one report is deterministic under either root. Pair TVs with the starter are κ.

The starter alone has score s. The named continuation rises by (ld+κ)/2 on its active branch and by zero on its inactive branch. For example under root 1 the joint event (A=0,B=1) has conditional probability ld+κ and under root 0 it has zero, creating precisely the first gain. On A=1,B=0 the signed plus-root excess is d(1−s)+κ≥0, so no contrary decision is needed. For BC the score is s. Hence A=s+ld+κ and F=s+(ld+κ)/2. The difference is (ld+κ)/2, which equals the stated minimum. At d=0 or 1 the construction and value extend directly (both give zero gap).
