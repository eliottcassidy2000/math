# Two nested gate charges can amplify third-frequency discrepancy

Compare the [common-origin logarithmic bound](https://github.com/eliottcassidy2000/math/blob/6f2dc001091bdc9cf04d52532e35fbe979545c74/research/lagrange-gilbreath-boundary-third-frequency-log-sharp.md), [Hadamard's exact aligned one-mask exponents](https://github.com/eliottcassidy2000/math/blob/94469d3002c0ffe7755695f44261c9c7298b0b14/research/hadamard-gilbreath-sharp-all-odd-frequency-mask-exponents.md), and the [atlas power-saving veto for arbitrary shifts](https://github.com/eliottcassidy2000/abstract-structures/blob/84ddea2c6c943065f972a45c48467469f25966e3/abstract-concepts/gilbreath-bounded-charge-odd-frequency-veto.md). The logarithmic improvement cannot extend to the common-*path* filter even for just two charges. It is the common *origin* that matters.

Let T=8^d, c=(T−1)/7 with all base-eight digits 1, and a=2c, b=4c. In a window of length T with local coordinates x=0,...,T−1, take the XOR of
```
f(x) = 1[(x AND a)=a],
g(x) = 1[((x+c) AND b)=b].
```
Their intersection has exactly 2^d positions, all 0 mod 3. To see this, scan octal digits from the right. With incoming carry zero, the first mask admits x-digits 2,3,6,7. Adding 1 and testing the four's bit leaves exactly 3 and 6, both with outgoing carry zero. This closes induction and supplies every choice. Both digits are multiples of three, so all the intersection phases agree at a primitive third root.

One marginal has modulus one on the local aligned dyadic window. The translated marginal is O(log T), by the one-mask arbitrary-interval bound: translate the phase and decompose its address interval into aligned pieces. Since XOR is f+g−2fg in integer arithmetic, the third-frequency modulus for the XOR is **2 T^(1/3)+O(log T)**. Thus even at period three the general shifted class can have genuine power growth.

This pair obeys [Euclid's nesting criterion](https://github.com/eliottcassidy2000/math/blob/30bde7b662ea48e2a82f22d33428e51f5e8d832f/research/euclid-gilbreath-multiple-gate-nesting-and-sharp-polynomial.md) on an enclosing gate word of length T+c. Use indices (k,u)=(a,c) and (l,v)=(b,0); the corresponding charged intervals are nested since 0≤c≤b−a=2c. The local window starts at c, so on it the two masks are exactly f,g above. Also c+a=3c≤T+c and b≤T+c. This proves that there is one path with two charged gates, not that arbitrary height data can keep an apex hot along it. No prime-gap or genuine height-survival assertion follows.

The reusable construction is a two-mask block with two accepted digits of the same phase and a carry reset. Repeating it turns coherent intersections into a power rather than a sum of edge errors.
