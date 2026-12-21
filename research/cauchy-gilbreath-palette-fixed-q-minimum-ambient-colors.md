# Fixed palette: the first ambient dimension that restores balance

This refines the [two-width window](https://github.com/eliottcassidy2000/math/blob/ee2fa757c924e37309b30dec3e602a32df20c9c5/research/cauchy-gilbreath-disconnected-palette-single-balance-transition.md) using [Erdős's full-palette cutoff](https://github.com/eliottcassidy2000/math/blob/a6f12f2281076da5138d273da7f29eb5569bc9a0/research/erdos-gilbreath-full-palette-central-binomial-cutoff.md). Hold residual width L and the number q of active forbidden colors fixed, allowing the ambient number m≥q of inventory colors to vary, with m≥4. Put w=ceil(L/2), v=floor(L/2), D=binomial(L,v), a=wv, and δ=D−(q−1).

For all sufficiently large L:
- If δ≤0, balance never wins at any finite m.
- If δ≥a+1, balance wins already at m=max(4,q) and thereafter.
- If 1≤δ≤a, the first ambient dimension at which balance wins strictly is

      m_* = ceil(aD/δ − (a+L−1)/2).

There is no integral tie in this middle range, even when the argument of the ceiling is integral.

## Monotone ambient-dimension test

Let T(n)=binomial(m+n−1,n), defined by its rising factorial also for real m>0. The balance comparison is G(m)=R(m)+(q−2)H(m)−(q−1), where R=T(w)T(v)/T(L), H=T(w)/T(L). Its derivative divided by H is
     
    sum_{i=0}^{v−1} [w T(v)/(m+i)−(q−2)]/(m+w+i).

For v≥2, w T(v)/(m+v−1)≥m since T(2)/(m+1)=m/2, this ratio is nondecreasing in v, and w≥2. Thus G is strictly increasing on m≥q. Its limit is δ. This proves the first case. For δ≥a+1 and q≥4, the Erdős cutoff gives G(q)>0. For q=3 at m=4 the one-unit split beats concentration whenever L>2, so the two-candidate theorem gives the same conclusion.

## Exact rounding inside the correction band

Write t=q−2, X=aD/δ, B=(a+L−1)/2, M=X−B. In the band 1≤δ≤a, we have X≥D, with M−q≥a−1−B tending to infinity uniformly (the minimum over the band is at δ=a for large L). Define
     
    c_2 = sum_{i=0}^{v−1} ((w+i)^2−i²)/2 = a(L−1)/2,
    c_3 = sum_{i=0}^{v−1} ((w+i)^3−i³)/3.

For |h|≤1, expansion at m=M+h of R/D=product_i (m+i)/(m+w+i) gives
     
    R/D = 1 − a/X + a h/X²
            + [a B²−(c_3+a c_2+a³/6)−a h²]/X³
            + O(L^8/X^4).

This follows by first expanding the logarithm at m, then exponentiating and using m=X−B+h; the quadratic coefficient in 1/m is aB. The coefficient at h=0 simplifies to a³/12+a(L−1)²/4−c_3. Since c_3=O(L^4) but a³ has order L^6, it is positive for large L. Also tH≥0, so G(M)>0, even if M is integral. At h=−1/(2δ), the negative term Da h/X² dominates both the cubic remainder and tH: the cubic-to-leading ratio is O(δ L^4/X), and tH≤D(L/m)^v, exponentially smaller even than D/X³ for large L, since X≤aD and v grows linearly in L. Thus G(M−1/(2δ))<0. The rational M has denominator dividing 2δ. Every integer below ceil(M) is ≤M−1/(2δ), so monotonicity proves the claimed strict integer cutoff.

The rounded correction concerns only the finite crown model. It neither constructs a prime tape nor proves a Gilbreath bound.
