# Even residue extensions turn the critical pole double

For the first Connell–Dujella curve at odd good primes, let W₂ be the 2-primary order over F_{p²}, and S₂=log₂ W₂. From the [joint twist law](https://github.com/eliottcassidy2000/math/blob/b3d029673a4e556ab0a6a8a127984ecd0a279196/research/connell-dujella-quadratic-twist-and-extension-joint-smith-law.md) and [base-field mass law](https://github.com/eliottcassidy2000/math/blob/02ea324b4f86f7433aefd4c5515cba0f6a4daa8c/research/connell-dujella-dyadic-moment-spectrum-conditional-growing-caps.md), the exact Haar law for n≥6 is

    P(S₂=n)=16(n−4)2^(−n)−1536·4^(−n).
    P(S₂≥n)=32(n−3)2^(−n)−2048·4^(−n).
    E[min(W₂,2^N)]=8N²−40N+1024·2^(−N)  (N≥6).

At each fixed precision the probabilities are also prime densities. By contrast, the base-field capped order mean has linear growth in N. The double pole is from the common split eigenframe, and independence only after averaging the split determinant coset.

## Derivation

Write P(z)=E[z^S] for the base field. Let G(z)=1/(2−z), the generating function of a geometric random variable on nonnegative integers with success probability 1/2. On the q≡3 mod 4 branch (probability 1/2), the original exponent S=1+f has generating function z^4 G. Over the quadratic extension its log-order is 2+f+g, with f=3+Geom and g=2+Geom independent after averaging q. Thus the extension generating function on that branch is z^7G². On q≡1 mod 4 each exponent increases by one, so the base-field contribution from that branch merely shifts by two. Combining gives

    P₂(z)=z²P(z)−(1/2)z⁶G(z)+(1/2)z⁷G(z)².

Now substitute P(z)=12(z/2)^4/(1−z/2)−96(z/4)^4/(1−z/4) and expand. Sum the two series to obtain the tail; at j=6 it equals one. The capped expectation increases at step j>6 by 2^(j−1)P(S₂≥j)=16(j−3)−1024·2^(−j), with initial value 64 at j=6. In particular the moment threshold remains θ<1 but the blowup near one is quadratic, not linear. For a fixed even m, replace S₂ by S₂+2(v₂(m)−1); fixed odd degrees leave the original law unchanged.

## Growing lower bounds over actual primes

A cap min(W₂,2^N) is a nonnegative class function on Q(E[2^N]): read the kernel of F²−I modulo 2^N and then cap its size. Consequently the [whole-field unconditional growing window](https://github.com/eliottcassidy2000/math/blob/9b8f9ad39aa5c051283cf50780b6bfe6ceaeaffd/research/connell-dujella-effective-growing-dyadic-mean.md) applies unchanged to this different weight, with N=(1/4−o(1))log₂ log X and relative error o(1), giving

    liminf mean_{p≤X} W₂ / (log₂ log X)² ≥ 1/2.

Under GRH just for the dyadic division fields, the [same relative Chebotarev error](https://www.numdam.org/item/10.1007/BF02698692.pdf#page=13) gives N=floor((1/8−ε)log₂ X), hence liminf mean W₂/(log₂ X)² ≥ 1/8. For fixed even m the coefficients are multiplied by 4^(v₂(m)−1). These are lower bounds, not mean asymptotics. The improved base-field point/line estimates do not transfer by simply dropping degree-two prime ideals: a two-cycle contributes two fixed points to F² and none to F.

Archive analogy: [Ferrers critical moments](https://github.com/eliottcassidy2000/math/blob/14f09c0d09326de4d57a2db9a77850b43389810d/05-knowledge/results/slack_seminar_ferrers_critical_moment_window_20261210.md). In the base field each dyadic shell contributes asymptotically a constant; on the split extension two independent channels share the total depth, adding a linear number of compositions of that depth. This averaging cannot be performed at a fixed determinant.
