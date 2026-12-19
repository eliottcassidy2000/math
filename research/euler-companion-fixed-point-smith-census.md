# Fixed-point Smith census for the marked companion

The [weighted chart](https://github.com/eliottcassidy2000/math/blob/7992de4ac760a8875cc454a9166fab9f4974d340/research/companion-weighted-chart-exact-rank-one-and-return-torsion.md) gives the exact number of whole turns before a marked point returns. The following counts fixed points of *any* iterate, including periods shorter than a whole turn.

Use T=C+d u e_rᵀ, where C is the cyclic permutation e_i→e_(i+1) and u is the all-ones column. Over Z_p suppose s=v_p(d)≥1 for odd p or ≥2 for p=2, and put a=1+d. For j≥1 let g=gcd(r,j). The cokernel of T^j−I over Z_p has free rank g−1 and one possibly nontrivial finite cyclic slot, of exponent
```
e = s+v_p(j/g)+v_p(r/g).
```
In particular the fixed-point count modulo p^k is p^((g−1)k+min(k,e)). Differences by divisor inversion give the exact number with any particular minimal period.

**Proof.** Write the cokernel in generators x_i for the coordinate basis, and adjoin U=Σx_i. The telescoping formula T^j−C^j=d Σ_(t=0)^(j−1) a^(j−1−t)u e_rᵀ C^t gives relations x_(i+j)−x_i + d h_i U=0. Divide the successor permutation into its g cycles. Eliminate all but one representative y_b on each cycle by using all but the last relation. On a given cycle the remaining relation is d(Σ h_i)U=0. Times t for which e_rᵀ C^t hits that cycle form one residue class modulo g, so Σ h_i is a unit power of a times 1+a^g+⋯+a^((j/g−1)g). Its p-valuation is v_p(j/g) by lifting the exponent. Thus all g relations on U generate the same ideal.

Each eliminated x_i is its cycle representative plus a multiple of dU, so U=Σ x_i becomes (1+dL)U=(r/g)Σ y_b for some integer L. Its left coefficient is a p-adic unit. Eliminate U. This leaves g generators with one relation, a multiple of the primitive sum of the generators, and the coefficient has valuation e as claimed. Kernel size modulo p^k equals cokernel size since this is a square endomorphism of a finite group.

## The cubic example

For r=3,d=18 the exact number of states by minimal period is:
```
modulus    period 1    period 3    period 9    period 27
27               27        6534       13122            0
81               27       59022      118098       354294
```
Direct enumeration over both finite cubes agrees. Notice that the fixed-point slot at j=1 has depth v₃(d)+v₃(3)=3, whereas the whole-turn slot at j=3 has depth v₃(d)=2. A longer iterate sees a larger free part but a *shallower* finite slot. This distinguishes degeneracy of the diagonal/plane gluing from the return depth on a named mixed vector. Neither supplies a proper factor at any Fermat rung.
