# Variable reading depth reduces the optimal invisible-center cost to an exact linear law

Fix an odd prime p and a desired nonzero center C_(p^z), z≥1. Among all groups V⋊Aut(E) in the [variable-depth affine model](https://github.com/eliottcassidy2000/math/blob/ee3ae91bd8f052347ac2f84502351e69b518e01a/research/euler-multiheight-affine-variable-reading-depth.md), with V an Aut(E)-invariant subgroup and the entire center invisible in abelianization, the **minimum group order is exactly**
```
p^(6z−2) (p−1)^2.
```
It is attained by E=C_(p^z)⊕C_(p^(2z)), with V=p^z E≅C_(p^z). Up to the prescribed module coordinates, this is the unique optimum. This permits depth to vary and uses the [minimum bank](lagrange-multiheight-affine-minimum-translation-bank.md); it does not contradict the cubic cost when depth is fixed at one.

## Lower bound

Let A be the top height and u the exponent length of V. Then z=A−u. Write x for a cumulative multiplicity, counted from the tallest coordinate down, and d_x for its gap (zero when x is not an actual cumulative multiplicity). Let m be the total rank, so d_m≥1 and Σ_x d_x=A. The determinant rule says that invisibility is exactly d_x≤u+v_p(x) at every occupied x. In particular d_1,d_2≤u, since p is odd.

The p-weight in the standard order count of Aut(E) is S=Σ_x x² d_x: a layer of cumulative rank x contributes x² ordered coefficient positions. The invertibility multiplier is ∏_i∏_(1≤j≤m_i)(1−p^(−j)), where m_i are the individual block multiplicities, and is at least (1−1/p)^m. Since V has an element of order p^u, |V|≥p^u. Thus the full order is at least p^(S+u)(1−1/p)^m.

There are two cases, leaving the contribution of the final occupied cut available as extra slack:
* For u≥z, charge cost 1 to position 1 and cost 4 to all remaining positions. This gives S+u≥4(z+u)−3d_1+u≥4z+2u≥6z. If m≥3 there is additional slack at least m²−4 from the last cut.
* For u<z, charge costs 1,4,9 to positions 1,2,and the rest. Then S+u≥9(z+u)−8d_1−5d_2+u≥9z−3u≥6z+3. In this case m≥3, since the first two possible positions can consume only 2u<A. The last cut adds at least m²−9 more slack.

In either case with m≥3 the p-exponent exceeds 6z by at least m−2. This more than pays for the change from (1−1/p)^2 to (1−1/p)^m: the ratio is at least (p−1)^(m−2)>1. Rank one is impossible for an invisible nonzero center, since its sole gap A cannot be ≤u. At rank two a single height is likewise impossible (v_p(2)=0), so the two cut ranks must be 1,2 and u≥z. Equality forces u=z and d_1=d_2=z. The bank must have order p^u; the universal minimal invariant bank p^(A−u)E already has that order for this module, so it is the only choice.

The attaining group has Aut(E) of order p^(5z−2)(p−1)^2 and translations of order p^z. Its center is entirely derived and still has order p^z. This is an exact static affine construction, not a tower recurrence or choice of a branch during iteration.
