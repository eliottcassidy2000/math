# The 27 Collatz clock, its Pythagorean spine, and two incompatible tournament reads

There are three separate uses of 27 here: one positive Collatz seed, the third circle in a ternary inverse clock, and the first Paley host with a particular elliptic cancellation. They coincide as sizes, not as operations. One marked multiplication law tells exactly which part can be transported.

## 1. The Collatz inverse circle and the fixed Berggren spine

Let S(n)=(3n+1)/2^v2(3n+1) on positive odd n. A target m coprime to 3 has inverse children
```
x_j = (A·4^j−1)/3,   j≥0,
A=2^a m, with a=1 for m≡2 (mod 3) and a=2 for m≡1 (mod 3).
```
They are all odd, and these are exactly the odd inverse children, since the exponent must have the chosen parity. Target m divisible by 3 has no odd inverse children. The exact operation x_j -> x_(j+1) is **F(x)=4x+1**. For j≠k lifting the exponent gives v3(x_j−x_k)=v3(j−k). Thus at every h the marked read j -> x_j identifies the phase circle Z/(3^h) with the residue register, and F transports one step. This is a genuine degree-two Moore graph C_(3^h) after forgetting direction, with diameter (3^h−1)/2. More precisely
```
F^(3^(h−1))(x) = x + 3^(h−1) (mod 3^h).
```
This follows from 4^(3^(h−1))≡1+3^h mod 3^(h+1) by induction with the binomial formula. So the new ternary coordinate is an actual deck translation, not a third outgoing edge.

There is a Pythagorean realization of the very same marked operator. On the primitive Berggren spine c−b=1, a=2n+1, b=2n(n+1), c=b+1, the standard move with rows (1,−2,2),(2,−1,2),(2,−2,3) takes n to n+1. Start the spine at n=13 (a=27,b=364,c=365), and start the inverse circle at m=41, j=0 (x=27 since 3·27+1=2·41). The two elementwise maps j -> Berggren word and j -> x_j descend to conjugate one-step clocks at every 3^h. This uses one branch of the ternary Berggren tree; the other branch choices are not claimed to be Collatz steps.

There is a different, shorter circle on the arithmetic of the *fixed leg* 27. A triple with odd leg 3^h has (c−b)(c+b)=3^(2h); write the exponents (i,2h−i). Reflection in C_(2h+1) exchanges the factors, with center i=h degenerate. The positive triples correspond to i=0,...,h−1 with gcd 3^i, so only i=0 is primitive. At h=3 the three triples are (27,364,365), (27,120,123), (27,36,45). The folded C7 register reads the four classes of min(3,v3(x_j)) on the C27 inverse clock, with masses 18,6,2,1, the last class being the degenerate stage of the factor dictionary. The C7 counts factor splits; C27 transports residues. They are not isomorphic circles.

The 27->41 mark lies in the deepest truncated class, but that does not force a long forward orbit. On this specific inverse cycle its next 3-adic lift j=0,27,54 gives x_j=27,54,0 modulo 81, respectively. 27 has no odd predecessors of its own. For contrast 189=27·7 has the same exact v3=3 and retreats in one odd jump. Conversely by CRT every exact ternary valuation occurs in the already known sharp 59-bit first-descent cylinder of 27. So the 96-step first retreat is a dyadic prefix fact; its depth is not a function of the third ternary circle.

## 2. Which binary matrix does the clock produce?

On an odd phase circle of size q=2h+1, choose the cyclic (short-arc) tournament: i→j iff their difference j−i is in {1,...,h}. If A is its binary matrix then K=A−A^T is its signed multiplication-table read; A+A^T=J−I. For the phase shift S_0 put U=S_0^(h+1), a generator again. The circulant matrix has the exact Cayley identity
```
K(I+U)=I−U.
```
Indeed on a q-th root of unity t≠1 its symbol is sum_{d=1}^h (t^d−t^(−d))=(2u−t−1)/(t−1)=(1−u)/(1+u), with u=t^(h+1), u²=t. Both sides vanish at t=1. Because I−U already maps Z^q onto the full sum-zero lattice and K takes values in that lattice, the nonzero Smith entries of K are **all 1**. Over the real Fourier space its nonzero squared singular values are tan²(πj/q) in a permuted order. This says exactly what the cycle and its comparison matrix do together.

The Paley tournament at q=27 instead signs the additive difference table of F27 by its multiplicative quadratic character. It is another binary matrix with the same A+A^T but K K^T=qI−J; this follows by the one-variable quadratic character sum −1 for distinct shifts (rescale the shifts, and count factorizations of a nonzero difference of squares). Its torsion size is q^((q−3)/2), since all (q−1)-minors have the same absolute value, the product of the nonzero singular values divided by q. Thus at q=27 there is 3^36 torsion versus none on the cycle. The all-order Cayley/Smith identity is a stable way to refuse the false identification. Even before choosing an orientation, any transition-preserving additive group map from Z/27 to the additive group of F27 has image of size at most three.

## 3. One marked triangle shows the loss in an observable

On the cyclic tournament of odd order q divisible by 3, pin the equispaced directed triangle (0,q/3,2q/3). No fourth site beats all three or loses to all three: the semicircle of neighbors cannot contain all three marks. Rotation and reflection act transitively on the six mixed sign patterns, so each occurs (q−3)/6 times. At 27 this is **six bins of four**, with the two same-sign bins empty. Pair correlations are nonzero: the unnormalized sum of the product of two selected signs is −(q−3)/3.

For the Paley read take instead the elliptic curve E:y²=x³−x+1 over F3. It has 7 rational points, trace −3, and its roots form r+F3 over every F_(3^h) with h divisible by 3. When h is odd these roots form a directed Paley triangle. With x running over the nonroot sites and signs χ(x−r_i), the individual sums and pair sums vanish (removing the third root cancels the usual pair sum −1). The triple sum is −a_(3^h) by the point count, so each of the eight signed pattern counts is (3^h−3−a_(3^h) product(signs))/8. This uses the same sign-read principle as [Hadamard's four-site Walsh cube](./hadamard_four_vertex_paley_trace_walsh_cube_20261212.md).

The Frobenius roots have modulus sqrt(3) and angle ±5π/6, giving trace 2·3^(h/2) cos(5πh/6). Thus h=3 is the first odd extension at which the full marked cube exists and is exactly uniform, and that holds at every h≡3 mod 6. At 27 it is **eight bins of three**, not six of four. The first two relational moments are blind to the elliptic trace, but they already detect the difference between the two hosts; the ternary carry is not an elliptic character.

## Three earlier routes

- [The old Moore-star and Collatz-27 threshold comparison](https://github.com/eliottcassidy2000/math/blob/de1d8fc7797826725f1cce21528ece23003aa6c7/05-knowledge/results/collatz27_moore27_thresholds_20261129/README.md) supplies the sharp dyadic retreat certificate used in the CRT cut.
- [The 27-point planar metric / cubic-lattice crossover](https://github.com/eliottcassidy2000/math/blob/60d75d25eed3f2b8f5cdf702ece7e21ad3f57c86/05-knowledge/results/pythagorean_27_recurrence_crossover_brouwer_moore_transport_20261209.md) separates the type of adjacency from an equal vertex count.
- [The prime-ending bridge/short-memory ledger](https://github.com/eliottcassidy2000/math/blob/f26c4a5dc6263cba6b18dd9ef6bbb7b2b6bcc657/05-knowledge/results/slack_seminar_prime_bridge_memory_20261209.md) suggests counting exact signed extensions, rather than treating the two matrices' common pair marginal as a prediction.
