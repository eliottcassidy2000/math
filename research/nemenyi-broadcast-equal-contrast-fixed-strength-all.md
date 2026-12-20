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

The move is to mix with a neutral component below the threshold and with an always-correct component above it. The same argument does not give a sharp matched-star TV cost away from d=1/3.
