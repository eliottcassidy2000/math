# Three exact orbit budgets can pass pairwise and fail together

Take odd k≥5 and N=2^k−1. Mark the doubling orbits of +1, −2 and +3 in the dual of C_N, omitting each of those three named characters from its own comparisons. These are distinct faithful orbits of length k, since minus one is not a power of 2 modulo N and 3 is a unit not congruent to any signed power of 2. There are no good nontrivial comparisons on other orbits.

By the [doubling telescope](gauss-arithmetic-tensor-exponential-unsupported-fourier-frontier.md), a split of integral mass two at distance d with 1≤d≤(N−1)/2 pays

    k log 2 + log cos(π rho(ad)/N)

on the corresponding orbit for a=1,2,3, where rho(z) is the least absolute residue. Give all three orbit budgets the common cap with rho replaced by A=(N+1)/4. The requirement is exactly rho(ad)≥A.

All pairs of caps can actually be met:
- a=1,2: d=A gives A and N−2A.
- a=1,3: d=(N−1)/2 gives (N−1)/2 and (N−3)/2.
- a=2,3: d=(N−1)/6 gives (N−1)/3 and (N−1)/2. The proposed d is integral since N≡1 mod 6.

But all three caps are impossible: the first two imply N/4<d≤(N−A)/2<3N/8. Thus 3N/4<3d<9N/8, so rho(3d)<N/4<A. The contradiction holds on every clock in the family, not just the first case N=31.

This extends [Euler's two-orbit example](https://github.com/eliottcassidy2000/math/blob/5a5453ac73b8fd9a0c248f9d99f37406e81a6b7c/research/arithmetic-tensor-fourier-leakage-seven-clock-orbit-tradeoff.md), [Riemann's linear frontier](https://github.com/eliottcassidy2000/math/blob/1e1a01137d28a0f2b6b9d4bbae046dfbec69f958/research/riemann-arithmetic-tensor-two-orbit-leakage-linear-frontier.md), and [Cauchy's](https://github.com/eliottcassidy2000/math/blob/2f0114eb04e423725d75d8de18e3f8c876369bfe/research/cauchy-arithmetic-tensor-index-two-exact-leakage-frontier.md) and [Euclid's](https://github.com/eliottcassidy2000/math/blob/bf690ea40e3e8ae3510782d962581052570a7e55/research/euclid-arithmetic-tensor-unbounded-two-orbit-unsupported-frontier.md) unsupported-frontier results. Even solving all pairwise joint budgets exactly does not suffice for a simultaneous marked lift. This is an arithmetic tensor model, not a claim that such orbit constraints characterize actual prime gaps.
