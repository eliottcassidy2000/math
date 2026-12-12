# The Rule 30 inverse reset clock on symmetric Markov tapes

On a stationary binary Markov target tape, let p∈(0,1] be the probability of switching to the opposite bit (marginal bits fair). The least consecutive rightward lookahead to certify the inverse source pair has mean
\[
 \frac{13}{2p}-4+2p .
\]
At p=1/2 it is ten, as in [the iid inverse readout](https://github.com/eliottcassidy2000/math/commit/30a87d42516aa01f7d31662e64231f0e80cc5591). The full waiting law is rational. In the persistent limit p→0, the scaled lookahead pL converges to a sum of independent rate-one exponential variables, with a random number 2G+B of terms; G is geometric of parameter 1/3 on {1,2,…}, and B is independent Bernoulli of parameter 1/2.

This is spatial inversion of a correlated target tape, not a model of the isolated seed's center or a claim that repeated inverse rows stay Markov. Positive p<1 permits every finite reset suffix with positive probability, so the pair-constant criterion is exactly the earliest consecutive-prefix certification, not only sufficient. At p=1 the formula still describes the automaton's reset time; if the decoder is allowed to use the deterministic alternating prior, it can certify the actual tape with a single bit.

## Marked reset transfer

The inverse boundary maps are g_0=(0,2,3,3) and g_1=(2,0,1,1). Because the stationary symmetric Markov chain is reversible, the law of the rightward prefix becoming constant is the law of prepending bits from right to left to the image of the full four-state set. Use the pair (image mask, last observed bit). The reachable nonsingleton states after a nonempty suffix are (13,0),(7,1),(9,0),(6,1),(12,0),(3,1),(5,0),(5,1), with mask numbers written in decimal. Only (12,0) can reach a singleton, and its next bit is zero with probability q=1−p. Thus the backward reset position and its exit pair are independent for this scan: the mark is state 3 with probability q, state 1 with probability p.

Let A(z), B(z), C(z), D(z), G(z) be the waiting generating functions starting at (9,0),(6,1),(5,1),(3,1),(7,1) respectively. States (13,0) and (5,0) have the same next transitions as (9,0). Put λ=zp/(1−zq). The transition equations give
\[
 A=\lambda B,\quad C=z(pA+qB),\quad D=z(pA+qC),\quad
 B=z(pz+qD),\quad G=\lambda A.
\]
As the first read sends the full mask to (13,0) or (7,1) fairly, the full generating function is
\[
 E[z^L]=\frac{z(1+\lambda)\lambda}{2}\,
 \frac{pz^2}{1-(zq)^3-z^2pq(1+zq)\lambda}.
\]

For the mean, the equations at z=1 give E_A=1/p+E_B, E_C=2+E_B, E_D=2+2q+E_B, E_B=1+p+qE_D, and E_G=E_A+1/p. With one initial read this yields the claimed formula. For p=1 the Markov-budget reset law is half at length four and half at five.

## Persistent limit

Substitute z=exp(−ps), so λ tends to λ₀=(1+s)^(−1). Dividing the denominator and numerator of B by p gives
\[
 E[e^{-spL}]\longrightarrow
 \frac{(1+\lambda_0)\lambda_0^2}{2(3-2\lambda_0^2)}.
\]
Expand the denominator as a geometric series. The term λ₀^(2G) counts 2G exponential waiting times, while (1+λ₀)/2 adds the optional independent one. This gives the stated weak limit. In particular the apparent 1/p slowdown comes from paired long constant runs, not a single exponential clock.
