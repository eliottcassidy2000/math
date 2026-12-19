# One shock odds governs every interior step of the reciprocal clock

[Euler's width allocation](https://github.com/eliottcassidy2000/math/blob/29cb24701d902dab9030e10472db42f9df93da34/research/absolute-shtuka-ordered-bin-clock-width-allocation.md) and the [closed-form feedback value](./absolute-shtuka-ordered-bin-tail-closed-form-reciprocal-clock.md) concern the continuum tail. In the finite ordered-bin model the same path has three more exact properties: constant interior lottery odds, an explicit least integrality multiplier, and a strict loss if one runs this clock and then simply stops instead of switching to a thin tail.

## Constant odds is an exact fractional-linear law

Write L=A(r+1)/r for the total width at the limiting endpoint, and label a current clock bin by t=r+j. Its width and shared prefix width are
```
a_t=L/[t(t+1)],    A_t=L t/(t+1).
```
For every nonterminal bin the required odds are
`c_t=a_(t+1)/(a_t A_t A_(t+1))=L^-2`.
The terminal odds differ: `c_T=(T+1)^2/L²`. The former profile is feasible through departure t exactly when t(t+2)<=L², by the nonwinning count condition. For integer r,L this means the last included index T is at most L if there is at least one departure.

Conversely if successive odds equal c>0, then
```
1/A_(t+1) + c A_t = 1/A_t + c A_(t-1) = C.
```
Thus their prefixes follow the same fractional-linear map x → 1/(C−cx). At the double fixed point C=2 sqrt(c), put L=1/sqrt(c); the coordinate A_t/(L−A_t) translates by one on the increasing side 0<A_t<L. This explains why the minimizing irrational-looking fractions produce a common rational odds whenever L is rational.

## Exact least multiplier for an integral clock bank

Take integers 1<=r<T<=L, with no other bins before the displayed bank (or interpret the result as the necessary contribution of the displayed bin coordinates when attaching a separate prefix). Then the least positive K making all its baseline and shock counts integral is
```
lcm( L lcm(r,r+1,...,T), T(T+1)/gcd(L,T(T+1)) ).
```
As usual K must also be large enough for the marked intervals and low-bin count to fit. This formula does not price the denominators of any separately attached prefix.

For all departed t<T the bin width is L/[t(t+1)], and its nonwinning deviation is 1/[L t(t+1)]. The latter forces K to be a multiple of L t(t+1); the least common multiple across departed t is exactly L lcm(r,...,T) because consecutive integers are coprime. The terminal baseline forces the second denominator in the formula. Earlier-bin terminal deviations multiply the departed denominators by the integer (T+1)², so add no requirement. The terminal bin's own deviation is (T+1)/(LT) and is already cleared. The positive jump to next bin at a nonterminal stage is A_t and the nonwinning jump there is t/[L(t+1)]; both are cleared. All other entries are combinations of these. This is a common-precision calculation, not an identification of the finite count parameter with the number of bins.

## Why the transition to a thin tail matters

Let A be the width up through initial index r, allowing a fixed earlier prefix, and compare only the remaining contribution from this bin onwards. If one runs the reciprocal clock through T and then stops outright, it is exactly
```
L/(1+L²) * (1/r - 1/T) + L(T+1)/[T((T+1)²+L²)]
 = L/[r(1+L²)] + L(L²-T-1)/[(1+L²)((T+1)²+L²)] .
```
The expression decreases strictly with T on the legal range r<=T<=L, for integer L>=1. Indeed for x=T+1 the derivative of (L²−x)/(x²+L²) has numerator x²−2L²x−L²<0 in this interval. The continuum gain is not a gain from a bare finite truncation: the terminal count shock in the exact ordered-bin objective cannot be substituted for the ideal thin payoff. A genuine thin continuation is what allows the ordered-bin bound to improve after using the clock.
