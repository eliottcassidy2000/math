# Exact moving-scale balance in shrinking ternary mantissa windows

The [leading-trit balance](https://github.com/eliottcassidy2000/math/blob/83a72805196d7d56b448e9014d04270c1a5ed882/research/collatz-leading-ternary-trit-exact-balanced-count.md) extends to an integer threshold ladder. For any positive integer u and any continued-fraction denominator q of alpha=log_3 2, consider the oriented arc from log_3 u to log_3 u + q alpha modulo 1. Its length is {q alpha}; taking the arc or its complement gives a thin window of length ||q alpha||. On either signed rail, in every step block with states at least u 2^(q-1), the count in that thin window differs from its expected length times the block length by at most
```
2 + q |log_3(P_end/P_start)|,
P_t = x_t / (3^o_t / 2^t).
```
The discrepancy 2 comes from the denominator window, not a loss of q. On a nonrepeating orbit with future minimum Y, the correction is O(q Y^(theta-1)/(log(2Y))^(3/2)), where theta=H_2(alpha), by [critical occupancy](https://github.com/eliottcassidy2000/math/blob/bf0d5e592b51393d59eb45a51bdd6f846143c488/research/collatz-two-ended-ballot-critical-moment.md) and dyadic summation. In particular this term tends uniformly to zero as Y grows when u 2^(q-1)<=Y. These are exact narrow-window counts along one fixed orbit, not independent parity constraints.

## The integer threshold cocycle

For a positive integer c let E_c(x)=floor(log_3(x/c)). At each shortcut step with x>=c:
```
E_c(T_s(x))-E_c(x) = b - (E_c(x)-E_(2c)(x)),
```
where b is 1 at an odd source and 0 otherwise. For even x this is exact halving. For odd x, comparing the target (3x+s)/2 against any threshold c3^z with z>=1 amounts to comparing x to the even integer 2c3^(z-1) up to a displacement of 1/3. At odd x that displacement cannot change the test. The levels z<=0 are handled by x>=c and T_s(x)>=x on odd sources. Thus one may replace (3x+s)/2 by 3x/2 inside E_c and get the claimed identity.

Apply the formula for c=u2^a, 0<=a<q, and telescope the scale index. At a fixed state let U=log_3(x/u); then
```
E_u(x)-E_(u2^q)(x) = floor(q alpha) + 1_({U} < {q alpha}).
```
Write G_q(U)=sum_(a=0..q-1) {U-a alpha}. Summing over time [t,t+N) gives the exact count identity
```
# hits in the oriented arc - N {q alpha}
 = G_q(U_(t+N))-G_q(U_t) - q log_3(P_(t+N)/P_t).
```
The sign of the last term is fixed by the rail. Passing to the complementary thin arc just changes the sign of discrepancy.

## Why q shifts cost only two units

Let p/q be the convergent. The q phases a alpha differ from the exact grid phases a p/q by displacements of one common sign, each strictly less than 1/q, since |alpha-p/q|<1/q². For any oriented circular arc, relative to the grid the movement can admit at most one grid point at its incoming endpoint and remove at most one at its outgoing endpoint. Its count therefore differs from q times its length by less than two. Now put ell={v-u}. Directly subtracting the fractional parts gives
```
G_q(v)-G_q(u)
  = q ell - #{a: {u-a alpha} is in [1-ell,1)}.
```
So the variation of G_q is at most two. No independence of parity and digits was used.

On any sufficiently late tail with minimum Y supporting the ladder, putting N>(2+epsilon)/||q alpha|| forces a visit to the thin window if the carry correction is <=epsilon. Putting N||q alpha|| large gives uniform finite-block frequency. For instance choose u=1 and the largest convergent denominator q allowed by 2^(q-1)<=Y; the window width tends to zero as the tail minimum tends to infinity. This guarantees rare **mantissa** returns; it does not force absolute-height returns or decide Collatz.

Archive transfers: the [marked dyadic clock](https://github.com/eliottcassidy2000/math/commit/eed957ff3c94dde33acc5c89646b84591598d1fc) calls for keeping the offset phase, not just the period; [quartic edit bands](https://github.com/eliottcassidy2000/math/commit/1020290c773140d35b856b52127bd799516b55da) suggest charging true boundary crossings separately from a bulk statistic; the [8–9 split clock](https://github.com/eliottcassidy2000/math/commit/5c7c02f80604e60d0145f623c6cc757cc2cddd8a) motivates a ladder whose intermediate coordinates cancel before reading the terminal window.
