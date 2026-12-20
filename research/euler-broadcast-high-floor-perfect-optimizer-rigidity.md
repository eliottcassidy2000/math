# All perfect optimizers at a high single-report noise floor

Let the root be fair. Impose the floor ε∈[1/4,1/2] on each single-report transition probability, and joint standard pair TV at most δ from the channel-matched independent star. [Hadamard's frontier](https://github.com/eliottcassidy2000/math/blob/e218a3ea814f6008505f7dc5a03abb350dcfa318/research/hadamard-broadcast-perfect-feedback-floor-exact-tv-frontier.md) gives the maximum gap 1/2−ε for perfect policies at every δ≥ε.

For 1/4≤ε<1/2, all attaining laws on the three queried coordinates, up to relabeling, form one interval. The starter must be symmetric, with error s in

    max(ε, 1−2ε) ≤ s ≤ 1/2.

Both continuations have symmetric error ε. Under root minus the four masses for (A,B,C) are

    000 : 1−s−ε
    001 : ε
    100 : s−ε
    110 : ε.

Under root plus reflect all bits and interchange B and C. Read B after A=0 and C after A=1. Each allowed s attains the maximum, at pair TV ε even if a larger radius is allowed.

## Necessity

As in the frontier proof, write x=P(A=1|R=0), y=P(A=0|R=1), orient A so x+y≤1, and orient each continuation so its chosen branch decodes the root. Let u,v denote B's two error probabilities, and let u',v' be C's. The fixed AB error is at most (1+x−y−u−v)/2; the fixed AC error is at most (1+y−x−u'−v')/2. If both are at least 1/2−ε, adding shows u+v+u'+v'≤4ε. The floor forces all four to equal ε, and then the two inequalities force x=y=s. Perfect decoding pins B's error to A=1 and C's error to A=0 under root minus. The role of A=0 and A=1 switches under root plus. This forces the stated joint law. The continuations are distinct since the target gap is positive.

## Sufficiency and the interval

AB has overlap only on A=1. Its doubled error is min(s−ε,ε)+min(1−s−ε,ε), which on this range is min(s,1−2ε). AC is reflected. BC has error ε (the discordant outcomes tie and the agreeing outcomes reveal the root), which is at least 1/2−ε. Therefore the best fixed error equals 1/2−ε exactly when s≥1−2ε. The floor also requires s≥ε. Under either root the AB checkerboard is of size ε times the likelihood of the starter's selected branch, so the joint TV is ε; AC is reflected. The BC joint TV is 2ε²≤ε.

At ε=1/4, the interval collapses to s=1/2. Its lower endpoint switches at ε=1/3. At ε=1/2 the optimum gap is zero and repetitions or other unclassified perfect policies may occur; the displayed family still supplies a witness. Extra unused reports are not classified.
