# The clean CRT tail is exactly Poisson-binomial

Use the [collision-free CRT tail](https://github.com/eliottcassidy2000/math/blob/fb19bc929a48669b641ede4a73b6d555da2060a8/research/gilbreath-shift-thirty-weighted-cap83-and-exact-tail-thinning.md), conditional on a fixed surviving mask after the active primes have been processed. If m sites enter the clean tail, the exact final survivor count has the distribution of a sum of at most m independent, *nonidentical* Bernoulli variables. This representation is for the count only; it does not make physical sites independent.

## The real-rootedness argument

Let P(z) be the survivor probability-generating polynomial. A clean prime with a legal residues changes j to j−1 with probability j/a. Hence the new polynomial is

    Q(z) = P(z) + (1−z) P′(z)/a.

Initially P=z^m. At every step a≥degree(P), since all live sites occupy distinct legal residues and thinning cannot add support above the entering count. Suppose P has degree d and distinct negative roots, with positive leading coefficient. At a root r, Q(r) has the sign of P′(r). These signs alternate, so Q has a root between each consecutive pair. If a>d, the leading coefficient of Q is the leading coefficient of P times 1−d/a, and the sign at negative infinity is opposite to that at the smallest root. This gives the one remaining root to the left. If a=d, the degree has dropped and the d−1 interlacing roots already exhaust it. Repeated and zero roots follow by approximating the roots by distinct negative numbers; the derivative formula is continuous and its limit is nonzero (Q(1)=1). The d=0 case is immediate.

Normalizing at z=1, each negative real root −r contributes a factor (r+z)/(r+1), i.e. a Bernoulli generating factor. Zero roots give certain survivors and omitted degrees can be filled by zero-probability Bernoullis. This also proves log-concavity of the count probabilities with the usual binomial normalization, via Newton's inequalities.

## Which way the independent-site approximation errs

The exact count is smaller in convex order than Binomial(m,μ/m), where μ is its exact mean (and μ/m is the common physical-site survival probability). To see this, average two Bernoulli parameters keeping their sum fixed. Conditional on all other terms, the expected value of a convex function increases by the increase in the parameter product times its nonnegative discrete second difference. Iterating pairwise averaging proves the comparison. In particular the exact probability of zero survivors can **never exceed** that of the independent-site binomial, and the same direction holds for the probability that all m survive. This explains the directional error in the cap-83 note's forty-site example, not just its magnitude. It also supplies a Chernoff upper bound for lower and upper deviations from μ using the binomial moment-generating function. The result does not automatically extend to an unconditional mixture over different active-prime masks.

## Optimal order when buying clean reads one at a time

For a separate early-stop objective, give prime q query cost c_q>0 and write x_q=1/a_q. With a fixed clean bank, stop once the count is at most k, or the bank is exhausted. Among fixed orders, sort by decreasing x_q/c_q to minimize expected query cost. Compare adjacent primes p and q after the same prefix. If j≥k+2 neither can finish on its own and both orders have the same two-step transition. If j=k+1, p then q has cost c_p+(1−jx_p)c_q for these positions, whereas q then p has c_q+(1−jx_q)c_p. The common future law is again unchanged because the two transition operators commute. The difference is j(c_p x_q−c_q x_p). If j≤k both plans have already stopped. Adjacent improvements prove the order rule even after averaging over the number entering the clean tail.

All of this concerns independent uniform compatible residue choices at the named primes. It does not approximate unrestricted primality or establish a new prime packet.
