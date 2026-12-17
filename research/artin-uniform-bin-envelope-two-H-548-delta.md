# The uniform Artin envelope sums to at most 2H

Retain the disjoint-microcell and common-normalizer improvements in the [736Δ note](https://github.com/eliottcassidy2000/absolute-shtuka/blob/9d1dbe259d9b2255cd04e18c9d4d444ec28dabdb/research/artin-uniform-bin-736-delta-source-constant.md). In the direct summation step, retaining the finite endpoint of the inverse-square integral gives the simpler bound

    Δ Σ_(r<R) f(rΔ) ≤ 2H,

so the same final arithmetic inequality holds with 548Δ in place of 736Δ. This uses exactly the original uniform grid and is a paper derivation, not a Lean patch.

Write A=|C1|, u=2εT≥1, M=1+T/u=1+1/(2ε)>5, λ=log M, L=log(2/ε)=log(4(M−1)), and α=ε exp(−u/2). Recall H=A(u²λ+u)+δu²M+u. As in the preceding proof, the left sum of a decreasing term is bounded by its integral plus Δ times its value at zero. Keep the endpoint factor 1−1/M in the inverse-square integral, using RΔ≤T. The coefficient of A in the resulting upper bound is

    u²λ/2 + [u(1−1/M)+Δ]L + Δu/2
       + (2+Δ)α(u/2+L) + 2α.

The combined factor of δT+1 is at most u+Δ+(2+Δ)α≤(3/2)u, since Δ≤1/4 and α≤5/64. Consequently these contributions are bounded by (3/2)(δu²M+u).

For the A term use two ranges. In either range u≥1 and exp(−u/2)<5/8.

- If 5<M≤9, use L≤(7/4)λ, λ<9/4, α≤5/64, and εL≤log(16)/8<7/20. The logarithmic contribution is at most (1/2+(8/9+1/4)(7/4))u²λ. Its excess over 2u²λ is at most (71/144)(9/4)u when u=1; for u>1 the correct comparison instead keeps the inverse-square part linear in u. Explicitly
  `u²λ/2 + (8/9+1/4)(7/4)uλ − 2u²λ ≤ (71/144)uλ`
  by u≥1. The remaining terms are at most `[1/8+(9/8)(5/64)+(9/4)(5/8)(7/20)+10/64]u < (7/8)u`. The resulting excess is less than 2u.
- If M≥9, then ε≤1/16, εL≤log(32)/16<1/4, α≤5/128, L≤λ+7/5, and λ>2. The logarithmic terms are at most (7/4)u²λ. All remaining A terms are at most `[7/4+1/8+(9/8)(5/128)+(9/4)(5/8)(1/4)+10/128]u < (5/2)u`. The spare (1/4)u²λ exceeds u/2. This again gives A(2u²λ+2u).

In the same normalizer assembly the first coefficient is now 1280q+(25/4)q²<548, and the other deterministic coefficient is 320q<548, using the certified q<427/1000. All input parameters and floor conditions remain those of the [pinned uniform-bin caller](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M14861.lean). No new prime bound or geometric identification follows.
