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
