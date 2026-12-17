# Both the seed and its companion can be square on every marked minus-rail dyadic class

In the [signed 24-step adjacent bank](https://github.com/eliottcassidy2000/math/blob/3d99301e0b11a9cd568581b9230ee366a4f6287f/research/collatz-signed-adjacent-24-mod81-and-square-asymmetry.md) compare n=2^ℓu−s and its fixed smaller companion m=2^(ℓ−1)u−s. For ℓ≥4, the plus-rail companion is 7 mod 8 and never square. On the minus rail the situation is stronger than a repair of a few post-run words: **on every prescribed odd dyadic class of u, infinitely many lifts have both n and m square**. Consequently this holds on each of the late certified classes at times 19–24 (and all earlier successful classes). The same dyadic address preserves the recorded meeting and pre-drop comparison. This does not impose an extra mod-81 receipt or a raw square chord.

## A Pell lift onto every dyadic address

Write α=1+√2, β=α²=3+2√2 and a_j+b_j√2=αβ^j. These give a_j²−2b_j²=−1. With j restricted below, set m=b_j² and n=a_j²=2b_j²−1. It remains to realize a prescribed u in
```
u=(b_j²−1)/2^(ℓ−1).
```
Take j=2^(ℓ−3)w, so all j are even. The map from nonnegative w to u is an exact dyadic isometry and fixes zero:
```
v₂(u(w)−u(w'))=v₂(w−w')   for w≠w'.
```
It therefore induces a permutation modulo every 2^D. Choose the unique residue w for the desired odd u mod 2^D, then vary positive w in that residue. This gives infinitely many exact positive Pell solutions without leaving the chosen dyadic cylinder.

To see the isometry, use the extension of v₂ to Q₂(√2), normalized by v₂(2)=1. The identities β−1=2α and β+1=2√2 α give
```
v₂(β^k−1)=1 if k is odd, and 3/2+v₂(k) if k≠0 is even.
```
For the even case, the first doubling uses β+1; each later doubling adds one, since its other factor is 2 plus a term of valuation >1. Odd multiplication preserves the valuation. The difference of Pell b-coordinates factors as
```
b_j−b_k = αβ^k (β^(j−k)−1)(1−β^(−j−k−1))/(2√2).
```
For even j,k the two valuation contributions are 3/2+v₂(j−k) and 1, giving v₂(b_j−b_k)=1+v₂(j−k). Each b_j is 1 mod 4 (induction under multiplication by β), so v₂(b_j+b_k)=1. Thus v₂(b_j²−b_k²)=2+v₂(j−k). Dividing by 2^(ℓ−1) with j=2^(ℓ−3)w gives the asserted isometry, including integrality at w'=0.

The square constraint is therefore a true sign asymmetry in the **same marked companion**, not a change to a different smaller source or to a different phase of a local congruence.

## The ternary mark can be retained too, exactly when it is 0 mod 3

For any K≥1, the same pair of squares can simultaneously retain **any prescribed u mod 3^K divisible by 3**, in addition to the arbitrary odd dyadic class. Divisibility by 3 is necessary simply because 1+2^ℓu and 1+2^(ℓ−1)u are both squares; if u is nonzero mod 3, one of them is 2 mod 3.

For sufficiency assume ℓ≥5, so every chosen Pell index j is a multiple of four. Then a_j,b_j≡1 mod 3 and β⁴=577+408√2 ≡1+3√2 mod 9. If j and k are multiples of four, the binomial expansion gives, at precision 3^(v₃(j−k)+2), a nonzero √2 coefficient in β^(j−k)−1 at valuation 1+v₃(j−k), with scalar coefficient zero at that order. Multiplying by a_k+b_k√2 shows v₃(b_j−b_k)=1+v₃(j−k), and b_j+b_k is a unit at 3. Hence v₃(u_j−u_k)=1+v₃(j−k). Once the dyadic class of j is fixed, vary j along that progression, whose step is a power of two. The 3-adic isometry after division by 3 induces a permutation of all u/3 residues mod 3^(K−1). This proves the simultaneous statement on one Pell exponent and includes every mod-81 mark with 9|u.
