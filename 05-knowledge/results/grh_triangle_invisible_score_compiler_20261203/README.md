# A triangle-invisible marked-score compiler for the GRH stream

**Status:** a second exact tournament encoding under the same analytic
hypotheses as the [previous GRH encoding](../automorphic_grh_tournament_chern_20261202/README.md).
No bound on the analytic inputs and no proof of GRH. The earlier
encoding uses Hamiltonian-path gains. This one uses a marked cubic
score, preserves the full tournament's directed-triangle count, and
composes by ordinal sum. It refines the physical mechanism of
[the 5988 recentering](../5988_recentered_unit_score_transport_20261203/README.md).
The prior analytic setting is related to
[Lagarias's generalized Li work](https://arxiv.org/abs/math/0404394).

## A signed cube on four marks

Let x_i=1+outdegree(i) and Theta(x)=(x^3-x)/6. For
a>=1 and b,c>=0, give four marked vertices exterior labels
(e,f) in {0,1}^2. Give them old and new target scores

    old: x+be+cf+a(e xor f),
    new: x+be+cf+a(1-(e xor f)).

Then the new-minus-old signed score polynomial on any single
test f is Delta_a Delta_b Delta_c f(x). For f=Theta it is
abc; for f=x or x^2 it is zero. This is the eight vertices of
a signed cube regrouped as four marked positions. In
particular equal-weight linear and quadratic measurements do
not see the transport.

Realize these scores on N=4a+b+c+8 vertices. Start with the
four marks, two disjoint sets of a transit vertices, and a
reservoir of 2a+b+c+4 vertices. Freeze the mark-mark arcs.
For each of the two odd-to-even label pairs, route a units
of outdegree from the losing mark through its transit
vertices to the gaining mark. Initially each path is
loser -> transit -> gainer; reverse both arcs. Nonparticipating
transit-mark edges may point to the marks. Choose x=a+4 so each
initial mark requires at least a+3 wins and therefore any
specified base scores (at most a+3) can be filled using the
reservoir. The reservoir never changes. Each transit score
is unchanged too. There are exactly 4a flipped arcs.

There is no change in the tournament's total directed
triangle count, since it is binomial(N,3)-sum_i binomial(d_i,2),
and the global first and second score moments are unchanged.
This does not promise that the same *labelled* triangles stay
cyclic. Negative gains use the reverse transition. A zero
digit is allowed, retaining the zero moment checks.

## Joining the digit blocks and sharp order within the marked model

For q>=0 put L=floor(cuberoot(q))+1 and write
q=q0+L*q1+L^2*q2 with 0<=qj<L. Use three signed cubes with
steps (1,1,q0),(1,L,q1),(L,L,q2). An ordinal join places every
arc from each earlier component to each later one, unchanged
between the two states. This shifts all local marked scores
in each component by the same integer. First and second moment
cancellation keeps its cubic-score gap unchanged under any
such shift (equivalently the third differences above are
independent of x). There are no cyclic triangles crossing
ordinal-sum components.

This encodes any signed integer q with twelve marked vertices,
O(1+|q|^(1/3)) total order and arc flips; each transition
preserves the total directed-triangle count. No construction
with twelve marked vertices can asymptotically beat the order
exponent 1/3 for this exact readout, since its magnitude is
at most 12*Theta(N). This sharpness is specific to a bounded
number of marks and a cubic score; the old logarithmic-order
Hamiltonian-path compiler has a different readout. Ordinal
sum also realizes addition of any finite collection of signed
gain blocks. The product primitive abc and additive composition
do not imply an efficient Euler-product or prime-correlation
compiler.

## Encode the same analytic coefficients

For each automorphic pi use the same pole-cleared completion,
height, coefficients C_n and fixed-error rounding
G_n=u_n+i v_n as in the prior note. Use two signed cube
compilers or join them into one board with two separately
marked groups of twelve marks. A marked gain is u_n or v_n,
not twice it, since this is not a Hamiltonian-path count.
If B_n is the joint board order then

    B_n = BigTheta((1+|G_n|)^(1/3)).

Thus under the earlier analytic hypotheses the streams have
bounded order for every pi exactly when GRH holds. When an
off-line zero gives a dominant modulus R>1, the old
width-L0 Vandermonde window has maximum |C_(n+j)| comparable
to R^n. Consequently the maximum board order over that
window is comparable to R^(n/3). Each individual transition
is triangle-count preserving; the numerical triangle count
need not be the same across unrelated n. The top Chern prefix
test also carries over unchanged after reading u_n,v_n from
the new endpoints, rather than from half path gains.

This is a firewall against a proposed proof using only
the triangle count *along each move*: the count never detects
the transported unbounded numerical signal. A proof would
need arithmetic constraints between the blocks, not just
preservation on the individual board.

Replay: node check.js.
