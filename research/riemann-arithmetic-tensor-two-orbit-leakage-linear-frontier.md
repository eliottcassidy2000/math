# The exact mass-two orbit frontier grows linearly with the clock

The [seven-clock tradeoff](https://github.com/eliottcassidy2000/math/blob/5a5453ac73b8fd9a0c248f9d99f37406e81a6b7c/research/arithmetic-tensor-fourier-leakage-seven-clock-orbit-tradeoff.md) belongs to an all-prime family. In the [formal per-orbit budget model](https://github.com/eliottcassidy2000/math/blob/6e569f722ff968a484c3a13ec46a07c4707b390c/research/arithmetic-tensor-fourier-leakage-exact-orbit-budget.md), take p=4r+3 and let the character permutation multiply by a generator of the nonzero squares. The two nontrivial orbits are the square and nonsquare cosets. Omit +1 from the square orbit and whichever of +2,−2 lies in the nonsquare orbit. When 2 itself generates the squares, this is exactly the original doubling clock.

Let C=((p−1)/2) ln 2, let g(j)=−ln cos(πj/p) for 0<=j<=2r+1, and write |z|_p for the least nonnegative absolute residue. For a pair of unit atoms at distance d=1,...,2r+1 the two budget requirements are exactly
```
(C−g(d), C−g(|2d|_p)).
```
Since −1 is nonsquare, either coset contains one index of each sign-pair. Multiplying by any nonzero d still gives one of each. The all-character product of |(1+zeta^k)/2| over k≠0 is 2^(-(p−1)), from evaluating 1+x+...+x^(p−1) at −1. Hence each full orbit costs C, and omitting its one edge subtracts the displayed g.

For d=1,...,r, the centered doubled residue is 2d; at d=r+1 it jumps to the maximum 2r+1, after which it decreases strictly as p−2d. Thus d=r+1 strictly dominates every earlier distance. From d=r+1 through 2r+1 the first cost strictly decreases while the second strictly increases, giving **exactly (p+1)/4 nondominated budget vectors**. Their individual minima are at opposite endpoints when p>=7.

The scalar total always selects d=r+1. On the nondominated interval, minimizing total is equivalent to minimizing cos(x)|cos(2x)| with x=πd/p in (π/4,π/2). Its logarithm is strictly concave there (second derivative −sec²x−4sec²(2x)), so a minimum is at an endpoint. At d=r+1 the product is sin(π/(2p)) cos(π/4+π/(4p)); at d=2r+1 it is sin(π/(2p)) cos(π/p). The first is strictly smaller for p>3. At p=7 this gives exactly distances 2 and 3 on the frontier, with scalar winner 2.

Thus the number of genuinely distinct choices lost by scalarization can grow linearly, despite only two separate registers and a measure of integral mass two. This is a sharp statement about the formal marked register; it supplies no estimate on arithmetic comparison leakage for actual primes.
