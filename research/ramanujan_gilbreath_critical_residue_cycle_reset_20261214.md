# Critical rare drivers give a killed residue cycle, not only a parity clock

Extend the [near-even two-state clock](https://github.com/eliottcassidy2000/math/commit/377e294c419103f5ed500f08e8f8c44f61a78a92) using the [deterministic signed residue obstruction](https://github.com/eliottcassidy2000/math/commit/a5ea12a100a48bd7718edffddfb062a402403826). This concerns fresh draws in a synthetic shared-fold model, not a randomness or handoff claim for prime gaps.

Fix q≥2. With probability 1−ε_C draw uniformly from the multiples of q in [0,C]. Otherwise choose a nonzero residue b mod q with fixed probabilities ν_b and draw uniformly from that residue class in the cap. Suppose C ε_C→λ∈(0,∞), and the support of ν generates Z/q. Encode a same-parity height interval as a center x and integer radius k, so it contains k+1 heights. Put [x]={x,−x} mod q. Fix the initial radius and center class as C grows; the actual center may vary.

**Limit generator on the C time scale.** Keep (k,[x]). A rare driver of residue b gives the jump (k,[x±b]), assigning each sign rate λν_b/2; coincident moves are added and null moves ignored. For every integer d with |d|<k and d≡−x mod q the common driver contributes rate q to

    ( floor((k+|d|)/2), [ceil((k+|d|)/2)] ).

Use either representative of the sign class: changing it negates the offsets and leaves the targets unchanged. Radius zero is absorbing. The fixed-radius absorption time divided by C converges in law and in mean to this finite-state clock. A wide-entrance interchange is not asserted.

## Two-height law and explicit mean

At k=1, the only possible common-driver collapse is at class zero, at rate q. This is exactly the projection of a symmetric walk on Z/q with jump law (ν_b+ν_(-b))/2 at rate λ, killed at zero at rate q. The quotient has floor(q/2)+1 states, not q distinct signed states. For z>0, with R_z=(zI−L)^(-1) for the *unkilled* full cycle generator L, the Laplace transform from r is

    E_r exp(−zT)=q R_z(r,0)/(1+q R_z(0,0)),

by solving the rank-one killing equation. Equivalently diagonalize L with the q characters: the denominator of the jth Fourier mode of R_z is z+λ Σ_b ν_b(1−cos(2πjb/q)). For q=2 the two signs give the same flip and the formula reduces to the earlier two-state model.

For a single rare residue b=1, the limiting mean from r∈{0,...,q−1} is **1+r(q−r)/λ**. Sum the killed Poisson equation over the full cycle: its generator has column sums zero, so the mean at 0 is exactly 1. Away from 0 the residual mean meets the centered-walk Dirichlet equation with zero endpoints at 0 and q. Its solution is the quadratic r(q−r)/λ, the same expectation recurrence used in [Doyle–Snell's gambler's ruin derivation](https://www.stat.yale.edu/~pollard/Courses/251.spring09/Handouts/DoyleSnell.pdf). At q=5 the means are 1, 1+4/λ, and 1+6/λ for the three folded classes. The rate of direct collapse at zero is q rather than 1, but excursions keep its total mean at 1.

## Why signs average but their quotient remains

Under common drivers the unrestricted midpoint preserves [x]. It mixes in O(1) draws within that class, uniformly in C for fixed q. Here is a two-step overlap argument. The first step can land inside [C/8,C/4] with probability bounded below: for targets below x with its signed residue use e=x−y, and for targets above x with the opposite residue use e=x+y. At least one sub-band has length C/16 or more and all selected drivers are legal. From that band every target ≤C/16 in the sign class is feasible, via x−y or x+y as appropriate, with probability at least 1/(floor(C/q)+1). This gives a uniform two-step minorization on lower-class targets.

The exact [residual-life stationary weights](https://github.com/eliottcassidy2000/math/commit/d3e673778f1084952066cf2ec8b4be0aaf10941b) for the common driver's midpoint law restrict to stationary weights on each closed class. In an orbit with two residues, pair the two arithmetic progressions after shifting them by at most q. The tail weights change by O_q(1/C) per position before normalization, while the total weight on the orbit is Ω_q(C); endpoints change the weight sums by O_q(1). Hence the two signs have stationary probabilities 1/2+O_q(1/C). Self-opposite residues do not need an internal sign mark, because both proposed target classes are already equal. This is why a nonsymmetric rare-driver residue distribution still gives a symmetric step on the cycle.

## Separation of timescales, including the higher-radius update

Before any strict common-driver shrink, the true center follows the unrestricted common-driver chain whenever a common driver is used. For a relative offset d, its interval has new maximal height k+|d| and new minimal height (k+|d|) mod 2. The resulting center and radius give precisely the displayed kernel. This requires the driver to lie in the open interval; all legal centers guarantee these drivers are within the cap. The majority shrink hazards at a fixed radius are therefore exactly their stated counts times (1−ε_C)/(floor(C/q)+1), independent of which sign representative is present. A rare driver is itself within the shrinking window with probability O_q(k/C) conditional on being rare, so on the C scale such simultaneous moves vanish. Outside that window the center is |x−e| and only the indicated signed residue move matters.

For a formal coupling, split time into blocks of floor(sqrt(C)) draws. Uniformly in the starting legal center, before the first exceptional draw or shrink the virtual uninterrupted common walk determines the hazards. Summing possible marks over the block costs O_k(1/C) for its initial mixing transient (bounded geometric series), and O_k(1/C) for double marked events (each conditional mark probability is O_k(1/C)). At virtual illegal centers suppress the hazard; they have within-class stationary probability O_q(k/C), and cannot occur along the true unshrunk trajectory. The resulting block transition rates are the displayed generator times block length/C, up to o(block length/C), uniformly over legal starts. Iteration gives convergence of the finite-state chain and its absorption law. From each state rare class jumps can reach zero and then the offset d=0 lowers any k>0; the chain has uniform finite-horizon positive absorption probability over its finite states. The same holds for the physical chains at large C by the uniform block estimates. Iterating this bound produces a common exponential tail on the rescaled time and thus convergence in mean.

Replay: 30,008 exact midpoint/radius cases, 32,836 physical strict-fold transitions, and 1,392 cycle mean residual identities. The sharp critical window comes from rare residue changes competing with direct collapse, not from the total driver histogram alone.
