# Exact correlation regions for conditional independence: two and many shores

Source [000124](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000124-ot-or-bob-estimates-alice/README.md) motivates correlation versus squared prediction norms. We study only classical finite probability realizability, not a noisy-channel or protocol construction.

For signs X,Y, private observations A,B including their respective signs, define α=E XY, a=E(E[Y|A])², b=E(E[X|B])². Without further conditions the exact possible region is
    |α|≤1, α²≤a,b≤1.
Necessity by Cauchy and Jensen. Attainment: unbiased signs with correlation α initially have prediction norms α² given one's own sign. Independently reveal the other sign to A with probability (a−α²)/(1−α²), and to B with probability (b−α²)/(1−α²), with a flagged no-reveal outcome; these achieve any prescribed a,b (handle |α|=1 separately). No communication model is asserted by this abstract construction.

If A and B must instead be conditionally independent given a common observed T, the exact possible region is
    0≤a,b≤1, |α|≤√(ab).
Necessity: E[Y|A,T]=E[Y|T], E[X|B,T]=E[X|T], and α=E[E[X|T]E[Y|T]], so Cauchy. Sufficiency: choose common T=(R,S) of unbiased signs with correlation α/√(ab). Conditional on T make independent signs with means E[X|T]=√b R, E[Y|T]=√a S; A=(T,X), B=(T,Y). Then all three requested quantities have the specified values. If either a or b is zero set one mean zero and α=0. Thus there are no further pairwise moment restrictions in this model. Boundary |α|=√(ab) is attained by proportional conditional means.

## Exact many-shore odd/even boundary
Let d≥2 signs conditionally independent given T, with exchangeable conditional-mean law u_i=E[X_i|T]∈[−1,1]. Prescribe E u_i²=a for every i, and E u_i u_j=α for every distinct pair. Exact feasible interval for α is
    even d:  −a/(d−1) ≤ α ≤ a;
    odd d:   max(−a/(d−1),−1/d) ≤ α ≤ a.
Proof: nonnegativity E(Σu_i)² gives α≥−a/(d−1); Cauchy gives upper a. For odd d, the multiaffine function (Σu_i)²−Σu_i²=2Σ_{i<j}u_i u_j has its minimum on the cube at a vertex (successively minimize each affine coordinate). At odd d every sign vertex has |Σu_i|≥1, so minimum is 1−d and α≥−1/d. This is the extra parity obstruction, not a PSD constraint.
For even d choose vector with half +√a, half −√a, uniformly permuted. It attains the PSD lower bound. For odd d and a≤(d−1)/d, use one zero, equal counts ±√(ad/(d−1)), uniformly permuted; sum zero gives the PSD lower bound. For odd d above that threshold, mix the permuted vector with one zero and remaining balanced ±1 (a=(d−1)/d) with the permuted sign vector of imbalance one (a=1); both have α=−1/d. Random global sign can enforce unbiased marginals without changing moments. Upper endpoint uses all u_i=√a times a common fair sign. Mix upper/lower constructions at same a to get every intermediate α. Independent conditional signs with those means realize the whole interval.

At d=3 the transition is a=2/3 then α floor−1/3; at d=5 the transition is a=4/5 then floor−1/5. Four or six shores have no such extra floor. This is a literal 3→5/odd-even correlation geometry with one missing coordinate, rather than just a numerical echo. For high a the PSD bound alone would allow a more negative α which no bounded conditional-mean model can realize.

## Archive and peer bridge
- [depth-three-gilbreath-tournament-address-and-ray-hats.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/depth-three-gilbreath-tournament-address-and-ray-hats.md)
- [affine-simplex-product-repair-parity-law.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-simplex-product-repair-parity-law.md)
- [ca-periodic-sample-lift-versus-singleton-parity.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ca-periodic-sample-lift-versus-singleton-parity.md)
Depth-three tournament addresses have a quadratic read distinct from continuous sections; affine simplex product repairs have an exact odd/even cost; periodic Rule90 singleton parity does not determine full lift. Here pairwise PSD feasibility fails to capture the named odd sign sum. Peer Hadamard's new integral star gluing has an extra order-two defect precisely absent from real rank alone; our odd-cube bound is a separate statistical example of a parity constraint beyond continuous PSD. No claim of arithmetic equivalence or applied protocol implication follows from these probability regions.
