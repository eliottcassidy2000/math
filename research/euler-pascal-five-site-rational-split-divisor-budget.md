# The rational central split needs a sixth-root gap in every odd base

Consider the rational branch H=28 of the [central five-site quantization](https://github.com/eliottcassidy2000/math/blob/86ddebf6a5e385af86fd842c717fdae30ae457e8/research/pascal-five-site-subroot-central-profile-quantization.md). For any sequence of central-2 five-site ties on this branch with Δ=4h/3−s=o(sqrt q), not necessarily prime powers,

    Δ+1 ≳ q^(1/6).

More arithmetically, q factors into four positive integers d₁d₂d₃d₄ with d₁,d₂=O(Δ+1) and d₃,d₄=O((Δ+1)²). In particular, if q has a prime divisor p, this branch needs Δ+1 ≳ sqrt(p), even when the complementary cofactor varies. This is a branch test for the rational split, not a bound for the other seven quantized branches.

## Mark both odd coordinates after quantization

Use the named orientation with b/h→1/3 and d/h→1. As in the [multiscale prime-power proof](https://github.com/eliottcassidy2000/math/blob/dfcbbb0d1091fac038feb1af7ce07d13be023f3a/research/pascal-five-site-prime-power-edge-multiscale-gap.md), let M=1+|Δ|, R=q−2d, T=6b−q and u=2a/q. Then R,T=O(M), while

    84u²−136u+36 = O(M²/q).

The two roots of this polynomial are 1/3 and 9/7. Quantization places u near the former, and this root is simple. Hence |6a−q|=O(M²). The positional sum a+e=s−2 differs from 2q/3 by O(M), so |2e−q|=O(M²) as well. Thus the rational split gives named integer marks even when the free real parameter disappears.

The trace identity for (a,−b,2,−d,e) implies q|abde, since q is odd. Therefore

    q divides (6b−q)(q−2d)(6a−q)(2e−q).

All four factors are odd and hence nonzero. Allocate each prime's valuation among the four integer marks, yielding the four size bounds. Taking their product gives q≪M⁶. Taking a prime divisor alone gives p≪M². The global upper edge bounds negative Δ by a constant, so these lower bounds on M give the stated lower bounds on Δ+1 for large q.

The proof shows how a four-factor divisor budget persists without a fixed cofactor, but it uses rationality of the split to mark the two odd coordinates. Nothing here constrains prime-gap values.
