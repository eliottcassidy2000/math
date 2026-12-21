# Multiple weighted shadows and the exact missing Gilbreath parity

Extend [three-shadow target rank](https://github.com/eliottcassidy2000/math/blob/e1b5d24a26db9e42bbb85230e5f5f00388f518c1/research/shannon-gilbreath-three-shadow-target-rank-all-depths.md) with [Euler's fourth-shadow actual-prime trade](https://github.com/eliottcassidy2000/math/blob/b1083623c56eaea99160147c304e5532244dc7a1/research/euler-gilbreath-four-shadow-eight-site-trade.md). Keep the row and column shadows, a+b, and the additional slopes a+s b for distinct integers s>=2 in S. Let t=|S|, D=sum S, L=k+l-1. Assume k>=D+3,l>=t+3; otherwise there is no nonzero trade.

The invisible signed integer board is exactly
    P=(x-1)(y-1)(x-y) ∏_(s in S)(x^s-y) Q,
    deg_x Q<=k-3-D, deg_y Q<=l-3-t.
This follows from the same prime factor specialization argument as the three-shadow identity.

For A(z)=[x∂_x P]_(x=y=z) mod2, only differentiation of x-y survives. Consequently
    δA(z)=z^(t+1) R(z) Q(z,z),
    R=(1+z)^2 ∏_(s in S)(1+z^(s-1)).
Every q=Q(z,z) of degree<N=L-4-D-t is possible, so the marked parity tape has exactly N missing directions. Equivalently its first and last t+1 entries are zero, and its polynomial is divisible by R (R(0)=R's highest coefficient=1). These are 2(t+1)+deg R=4+D+t independent constraints.

At depth d<L, construct the constraint matrix B on the d vectors (binom(j,r) mod2)_(0<=j<L), 0<=r<d. Its rows are the first/last t+1 coordinate reads and the coefficients of polynomial remainder modulo R. The target rank is N-d+rank(B). This works for every slope set and every depth, with no enumeration of the large tensor.

At depth three:
* t=0 recovers the mod-eight deficiency in the earlier result.
* t=1,S={2}: R=(1+z)^3. The deficiency is exactly [L≡2 mod8]. Indeed a kernel tape with its first two entries zero repeats (0,0,u,u). Ending in two zeros requires L≡2 mod4. For u=1 the polynomial is z²(1+z) times Σ_(j=0)^((L-2)/4-1) z^(4j). It is divisible by (1+z)^3 exactly when the number of blocks is even, i.e. L≡2 mod8.
* t>=2: there is **no** depth-three deficiency. Its Pascal kernel has first three entries zero, hence is identically zero. In other words the third parity row distinguishes every remaining diagonal trade mode, even though it cannot reconstruct the full two-dimensional trade.

For any finite slope menu the exact extra binary budget for the whole signed trade module is the target rank, by linear rank-nullity. Literal binary outputs on verified binary carriers coincide with these parity outputs. Euler's actual pair has only different parity, not two literal binary rows; neither this theorem nor the pair proves saturation on actual consecutive primes.

## Sharp total-degree moment cutoff for three shadows

Complement [Neményi's cubic-dead actual-prime trade](https://github.com/eliottcassidy2000/math/blob/f83653658791fa42f323dcf0e66057592c134efc/research/nemenyi-gilbreath-three-shadows-cubic-dead-prime-trade.md). With only three shadows, agreement of every mixed binomial moment through total degree h mod2 forces the Taylor coefficients of Q about (1,1) of degree <h-2 to vanish (for h>=2). The order of the trade generator at (1,1) is exactly three. Thus q(z)=Q(z,z) is divisible by (1+z)^(h-2), and every such polynomial of degree<N is attainable: lift (1+z)^j to (1+x)^u(1+y)^v with u+v=j inside the degree rectangle.

For d>=1 the remaining basis q=(1+z)^j has target read equal to the coefficients of (1+z)^(j+d+2) at m=d-1,...,L-2. By Lucas it vanishes iff no m in that interval is a binary submask of j+d+2. Hence the precise minimum complete moment order h is j_max+3, where j_max is the largest 0<=j<N having a submask in this interval; if there is no such j, the three shadows alone suffice.

For depth three this becomes:
    h=L-2 normally,
    h=L-3 if L=2^a,
    h=L-4 if L=2^a+1 (L>=9).
The L=5 case needs no additional moments. For the highest j=N-1 the Pascal exponent is L. It has an interior submask 2<=m<=L-2 except for powers of two and powers of two plus one. For a power of two the next exponent L-1 has all lower bits on; for a power plus one skip one more to exponent L-2. These are sharp *degree* cutoffs, different from the number of bits in the optimal linear bank.

This realizes the archive's [interpolation precision](https://github.com/eliottcassidy2000/math/blob/bfc301cd41b0f44cb745a5c7659c7d4c796c4e6d/research/project_zeros_scalar_interpolation_p_ordering_observer_precision_20261215.md), [mixed prime three-axis trade](https://github.com/eliottcassidy2000/math/blob/e1642a6dd7aba3a68e06b068203989611121a0fd/research/mixed_prime_quarter_cost_three_axis_trade_20261214.md), and [frieze-style integral gluing](https://github.com/eliottcassidy2000/math/blob/main/research/nemenyi-gilbreath-overlap-forest-arithmetic-tensor-smith.md) in an explicit parity projection. The extra shadows change the common polynomial divisor; the moment observer is a Taylor cut, while Rule 90 is a spatial cut. Those cuts provably retain different information.
