# One mixed quadratic–cubic gain sees every marked shell

This follows [Hadamard’s quartic blind-shell census](https://github.com/eliottcassidy2000/math/blob/378815c3e28be43b37169393d5e0720f3027797c/research/krawtchouk-quartic-triangular-shell-unique-five-blind-slots.md) and is distinct from the [projective classification with an unknown shell](https://github.com/eliottcassidy2000/math/blob/cd9feff71332939604bd05a1ba3b3acdff23fa6b/research/krawtchouk-projective-three-degree-shell-classification.md). Here the shell j is **known**. Degree-2 and degree-3 reporters share one unknown signed scalar amplitude and can be combined with known weights. We do not infer independently unknown amplitudes or recover an unknown shell from one number.

Let 0≤j≤m, u=m−2j, and use the conventional Krawtchouk gains
```
2 K₂ = u²−m,     6 K₃ = u(u²−3m+2).
```
For **every** cube dimension m≥4 and every shell j, the mixed gain **K₂+2K₃ is nonzero**. Among positive integer multiples of the cubic added to a plain quadratic this is the simplest: K₂+K₃ is blind at u=−1 in all odd dimensions, and K₂ has many holes. The conclusion is a pooled gain after normalizing the two degrees: for the raw coefficient of z^j in (1+z)^(m−r)(1−z)^r, multiply the degree-r output by binom(m,r), so the two gains have the same common factor binom(m,j).

## Classify the whole integer-weight family

For b≥2, put D=1+bu, which never vanishes on integer u. A zero of K₂+bK₃ satisfies
```
3m = u²+2+2(u²−1)/D.
```
Thus D divides 2(u²−1) and therefore 2(b²−1), since bu≡−1 mod D. The complementary divisor is −2 mod b, so write 2(b²−1)/D=bv−2. Then
```
v=2(b+u)/(1+bu).
```
For u≥2 this ratio is strictly between zero and two and hence must be one. This gives (b−2)(u−2)=3, so (b,u)=(3,5) or (5,3); the resulting m is respectively 10 or 4, with the wrong parity for a shell in both cases. For u≤−2 this ratio has magnitude less than one: set w=−u and use 2|b−w|<bw−1. Thus v=0 and u=−b, giving m=b²/3. For u=0,±1 the only valid sizes are at most one.

Consequently for m≥4 the **only** zero in the integer-weight family is
```
u=−b,      m=b²/3,      b≥6 divisible by 3.
```
The negatives b≤−2 follow by reflecting u. On a triangular tournament cube m=binom(n−1,2), bad weights are exactly b=3h from positive Pell solutions x²−24h²=1 where n=(x+3)/2≥5. The first is b=30 at n=26; b=3,h=1 would only give n=4. Thus every integer b≥2 not in this sparse Pell family provides an all-order triangular-shell bank.

## The weakest gain has a sharp square-root law

For b=2, set D=1+2u and J=D²+5−12m. A direct rewrite is
```
24(K₂+2K₃)=D J−6.
```
Since D is odd and m≡u mod 2, J≡2 or 6 mod 8. In particular |J|≥2. If |K₂+2K₃|/√m stays bounded on any sequence m→∞, then |DJ|=O(√m) implies J=O(√m) (since D is a nonzero integer), and hence |D|/√m→√12. This yields liminf at least 1/(2√3), including along triangular sizes.

Equality is attained along an explicit admissible Pell family. Set x=2n−3 (so 8m=x²−1). Start at (D,x)=(3,3), where J=2, and iterate
```
D' = 49D+60x,      x' = 40D+49x.
```
This is multiplication of 8D+(2x)√24 by (5+√24)². It preserves D²+3=12m, D≡3 mod 4 and x≡3 mod 8, so u=(D−1)/2 and m have the same parity. Once n≥5, u≤m holds (and remains so); the first nontrivial values are (n,m,u)=(135,8911,163). Every such gain is (D−3)/12 and the normalized gain tends to 1/(2√3). Therefore
```
liminf_(triangular m→∞) min_j |K₂(j)+2K₃(j)| / √m = 1/(2√3).
```
This measures the unnormalized integer gain. If physically reporting raw shell averages, apply their actual binomial normalization; do not interpret the square-root law as an operator-norm claim across unrelated normalizations.

Three archive transfers: the [triangular cubic Pell shells](https://github.com/eliottcassidy2000/math/commit/408682506e326e6cea2884fe11f1fd203d592d46) keep the triangular mark, the [Pell aspect frontier](https://github.com/eliottcassidy2000/math/commit/b8ef0c36bb9c2d1ba6a67b27983a6fd0e526aab3) suggests constructing a sharp-loss orbit rather than only deriving a nonzero bound, and the [9/4 marked arithmetic split](https://github.com/eliottcassidy2000/math/commit/3b121497b61bbb7b23d0a1a1071c78e92b65519c) stresses testing the parity of the same address before interpreting its gain. This is a shell observation theorem, not a proof of prime occurrence or the Gilbreath wall.
