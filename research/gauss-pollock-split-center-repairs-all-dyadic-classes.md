# A split-center seven-octahedron chart repairs every dyadic class

The [sharp reflection box](https://github.com/eliottcassidy2000/math/commit/b7c79c381c2ca7ff73307cf7ad861aac5e403cb3) still uses Q=x²+y²+z², hence misses all positive Q=4^e(8j+7). Split the centers without changing the singleton budget or the target residue mod 4a. This gives actual positive seven-term witnesses on **every** dyadic Q class up to a scale proportional to the center, including the old forbidden classes.

Let a=2^k≥16, D=2^floor(k/2), E=2^ceil(k/2), so DE=a. For an odd integer u set x=(Eu+D)/2, y=(Eu−D)/2; then x²−y²=au. Use the three symmetric pairs around a+t,a−t,a with radii x,y,z respectively (negative radius simply exchanges the two entries). The singleton remains c. All six indices are positive when |t|+max(|x|,|y|)<a and |z|<a. Expanding O(v)=(2v³+v)/3 gives exactly
```
N = 6O(a)+O(c)+4a Q,
Q = (D²+E²u²)/2 + 2t² + ut + z².
```
The sum of the three centers is still 3a. The baseline price of moving the two centers by ±t is 8a t², while the radius difference supplies 4at u. That odd linear coefficient is the new parity bit; it would disappear if the radii were forced equal.

## Uniform dyadic selector with actual positive indices

For any fixed odd u the map t↦2t²+ut has difference quotient 2(t+s)+u odd, so it permutes every ring modulo 2^j. In particular fix u=1 and z=0. For any power of two M≤a/4 and any residue Q₀ mod M, choose the unique t in [0,M−1] to give Q≡Q₀. The two radii obey max(|x|,|y|)=(D+E)/2≤a/4 for a≥16 (including nonsquare dyadic a), so all six paired indices are positive. Also 0<Q≤a²/4: (D²+E²)/2≤(5/4)a, and at t≤a/4−1 the quadratic-plus-linear part is ≤a²/8−3a/4+1, whose sum is ≤a²/4. Thus these are actual witnesses in a safe-sized window, not lifts only modulo M.

For every e such that 8·4^e≤a/4, select Q₀=7·4^e and M=8·4^e. The resulting Q belongs to an entire class excluded by the old three-square chart. At a=16, u=1,z=0,t=5, c=1, we have Q=71 and
```
20961 = O(25)+O(17)+2O(11)+2O(16)+O(1).
```
For dyadic a the singleton congruence still fixes c mod 4a independently, because O is a permutation mod 4a. Hence the repair keeps all seven slots and the same residue address. It does not guarantee the *prescribed integer* Q in its class, which is the remaining archimedean problem. The resulting inhomogeneous ternary form shows exactly where that problem now lives.
