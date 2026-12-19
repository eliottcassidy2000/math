# Biased input destroys exact finite forgetting in the stacked Rule 30 inverse

[Euclid's sharp fair-input proof](https://github.com/eliottcassidy2000/abstract-structures/blob/9e1b6fe77d3747c1eff09630f267d2a176b54d54/abstract-concepts/rule30-two-reverse-tail-law.md#the-general-2r-bound-is-sharp) gives exact forgetting after 2r fair bits for r stacked inverse steps. Replace the input (the edited bits of the given row) by iid Bernoulli(p), with 0<p<1. For every r≥1, exact independence from the entering stack at a finite time holds **iff p=1/2**. In the biased case forgetting is still exponential. This concerns an ambient inverse collar and does not assume compact predecessors or speak to the fixed Rule 30 center.

## A three-state obstruction at the first inverse layer

Write the inverse layer state as the two most recent bits, with the newer bit in the low position of its two-bit integer. Its update is b=s XOR OR(old pair), then shift the pair. The four states lump into A={0}, B={2}, C={1,3}. C has identical transition rows in its two physical states. In the order A,B,C the lumped transition matrix is

    K = [[1−p,0,p], [p,0,1−p], [0,p,1−p]].

Its determinant is p(2p−1), so for p≠1/2 no positive power can have identical rows. This remains an obstruction if entering stacks must come from consistent inverse histories: any first-layer pair can be obtained by choosing two appropriate given-row bits, independently of the earlier bits. Projection onto the first inverse layer is autonomous, hence higher stacks cannot forget exactly if this three-state quotient does not.

In fact the two nonconstant quotient eigenvalues are
    λ± = (1−2p ± sqrt(1−4p²))/2.
For p<1/2 the dominant magnitude is λ+, and for p>1/2 the conjugate pair has common magnitude sqrt(p(2p−1)). Let ρ(p) be this radius. The quotient's worst pairwise total variation after m steps is Θ_p(ρ(p)^m): on the two-dimensional zero-sum space the eigenvalues are distinct and the induced total-variation norm equals the worst row-pair distance. In particular the worst distance on the whole stack is at least ρ(p)^m. This does not claim equality of the quotient and whole-stack rates.

## Upper bound for every inverse depth

Write a Bernoulli(p) bit as a mixture of a fair bit with probability α=2 min(p,1−p) and a deterministic majority bit otherwise, with hidden choices independent across sites. In each disjoint block of length 2r the event that all choices are fair has probability α^(2r). On that event the fair-input theorem gives the same state law from every entering state. Consequently the 2r-step kernel has a common component of weight α^(2r), and the full-stack worst distance is at most

    (1−α^(2r))^floor(m/(2r)).

The lower and upper bounds hold for prescribed r, not for the actual single-seed orbit evolving in physical time. The argument separates finite equality of laws from ordinary exponential convergence: any nonzero bias preserves a finite-time distinction, however small.

## Archive transfers

The [tournament endpoint collision archive](https://github.com/eliottcassidy2000/math/blob/3ab621292d7c6c36f8a5d37cda765b69db7d2688/04-computation/endpoint_collision_geometry_s95.py) suggests comparing named states only after certifying the lumped observation. The [Mondrian collision-moment archive](https://github.com/eliottcassidy2000/math/blob/0661f0dc96ad9a5f36ecded721ecac26fde029a0/research/mondrian-hidden-fold-higher-collision-moments.md) distinguishes exact agreement of readings from small residual bias. Here the autonomous first inverse layer is the small invariant that makes the distinction rigorous.

A direct transition replay for p=1/3, 1/2, 2/3 gives row-count matrices
    [[2,0,1],[1,0,2],[0,1,2]],
    [[1,0,1],[1,0,1],[0,1,1]],
    [[1,0,2],[2,0,1],[0,2,1]],
divided by 3, 2, 3 respectively. The middle matrix has equal rows after squaring; the other integer matrices have determinants −3 and 6.
