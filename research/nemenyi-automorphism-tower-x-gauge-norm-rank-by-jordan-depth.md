# Exactly when freeing the X gauge enlarges the correction norm

Continue the [X-fixed power norm test](./euler-automorphism-tower-x-fixed-power-norm-test.md) for an already liftable middle element of order q=2^s≥2. Put B=E₀ (the fixed register including x), and let R and A be the induced actions on B and on the two-plane W. Write K=Hom(B,W) and K₀={h:h(x)=0}. The q-th power of an X-fixed lift lies in K₀. Take the norm N on K with conjugation h↦AhR⁻¹.

Let ℓ=1+max{j:x∈im(R−I)^j}, i.e. the length of the Jordan chain whose bottom can be chosen to be x. The extra dimension available when one allows X to move, but still insists on zero power at X, is exactly
```
dim((N(K) ∩ K₀) / N(K₀)) =
  2  if A=I and ℓ=q;
  1  if A≠I, q≥4 and ℓ∈{q−1,q};
  0  otherwise.
```
Thus at an order-four shear only X in a length-three or length-four bank chain can buy an extra correction, and it buys just one bit. This tells when removing the gauge can help a power test, not whether a particular nonzero power class is realized.

## Reduction to the marked chain

Take D=R⁻¹−I; its image filtration is unchanged from R−I. In a Jordan decomposition a fixed vector is a sum of bottom vectors. Select a shortest chain appearing with coefficient one, of length ℓ, and add to it the bottom-aligned length-ℓ portions of the other appearing chains. This invertible module change replaces that bottom by x. All remaining chains have independent norm contributions that are unchanged on passing from K to K₀. It suffices to compute on the marked chain alone.

Write its basis as b₀=x,b₁,…,b_(ℓ−1), so Db_j=b_(j−1), and interpret negative subscripts as zero. When A=I, the norm is hD^(q−1), hence has no X contribution unless ℓ=q. In that case the last basis vector can obtain either W direction from the free value h(x), neither obtainable from K₀.

When A=I+U with U the rank-one square-zero shear, summing the powers and then the odd powers gives
```
N(h)(b_j) = (I+U) h(b_(j−q+1)) + U h(b_(j−q+2)).
```
For q≥4 every such norm is zero on x. If ℓ≤q−2 the marked block gives nothing. If ℓ=q−1, only the final basis vector sees U h(x), a one-dimensional gain. If ℓ=q, the two final vectors see U h(x) and (I+U)h(x)+U h(b₁). Varying h(b₁) already gives the line im U at the last vector; the only new degree of freedom modulo it is U h(x), again one bit. For q=2, the requirement of zero norm at x forces U h(x)=0. If ℓ=1 there is no other output; if ℓ=2, varying h(b₁) already gives the full possible line im U=ker U at the last vector. Thus in either case freeing X buys nothing with a sheared plane.

The dimensions agree with direct binary rank calculations for q=2,4,8,16,32,64, all lengths ℓ≤q and both plane actions (252 cases).
