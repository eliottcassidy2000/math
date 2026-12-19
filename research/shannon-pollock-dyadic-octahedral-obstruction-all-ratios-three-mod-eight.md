# The dyadic octahedral obstruction at all center ratios 1:k, k≡3 mod 8

[Neményi's dyadic obstruction at ratio 1:3](https://github.com/eliottcassidy2000/math/blob/600f80035b28bf88afe72adc32c5eb6aa161b9e5/research/nemenyi-pollock-no-finite-smooth-center-bank.md#the-octahedral-obstruction-is-stronger-on-dyadic-centers) is a property of an entire octal class of ratios. For every fixed positive k≡3 mod 8 and all sufficiently large powers of two a, there is a represented same-parity near-corner norm whose four-term octahedral target cannot be repaired at **any** center of the same ratio 1:k. No smoothness restriction is needed.

Put A=1+k³ and c=(1+k)/2. For the quartet b±x,kb±y and norm Q=x²+k y², the scaled target is H=(3/4) times the octahedral total:
```
H = b(A b² + 3Q + c).
```
This is obtained by expanding O(n)=(2n³+n)/3. Since k≡3 mod 4, every same-parity norm Q is divisible by 4. Since k≡3 mod 8, c≡2 mod 4.

At the old center a take wall distances u=k²+2 and v=−1, giving x=a−u and y=ka−v. Both u and v are odd, and the norm is represented. With C=u²+k, the deficit from Aa² is
```
D = Aa²−Q = 2a(u+k²v)−C = 4a−C.
```
For large a this is positive. No strictly positive shifted quartet at a has this norm: after reflecting x,y, its wall distances U=a−|x| and V=ka−|y| obey 1≤U≤a, 1≤V≤ka. Its deficit is U(2a−U)+kV(2ka−V)≥a(U+k²V)≥a(1+k²)>4a.

At any positive repair center b the height lies between A b³+c b and 4A b³+c b. The old target is 4A a³−12a²+(3C+c)a. Thus b≤a−1 is excluded for large a by comparing the quadratic terms at b=a−1 (−12A versus −12), and b≥2a is excluded since its lower height already exceeds the target. Only a<b<2a could remain.

Now write a=2^j with j≥2. The old H has exact 2-adic order j+1, because H/a≡c≡2 mod 4. Any integer b in (a,2a) has v₂(b)≤j−1. A repair requires b|H, so H/b≡0 mod 4. But A≡0 mod 4 and any same-parity repaired norm Q' is 0 mod 4, giving H/b=A b²+3Q'+c≡2 mod 4 instead. This contradiction does not depend on the prime factors of b.

The proof separates real geometry from the two dyadic reads: k≡3 mod 4 is the norm condition, and k≡3 mod 8 makes the linear term have exactly one factor of 2. It supplies witnesses for each fixed ratio in this class, not a common target excluded in all ratios or a five-term obstruction.
