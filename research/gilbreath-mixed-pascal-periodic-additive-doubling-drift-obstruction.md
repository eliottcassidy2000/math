# Eventually periodic additive doubling corrections cannot extend the frozen Pascal train

The [near-doubling construction](https://github.com/eliottcassidy2000/math/blob/d1c65aa45edf72152ec1e6a543e674a06e77193b/research/gilbreath-mixed-pascal-infinite-trains-exact-base-two.md) uses a multiplicative return around a rational fixed point. There is a different obstruction if one tries to achieve exact base two with an **eventually periodic additive correction** and a fixed congruence for marked gaps.

Fix a dyadic width b, positive filler C, and scale K. Each block is full or even-site alternating, with marked gap G_j≡C mod K, and each seam gives its own depth-b hit, so G_(j+1)>2G_j. Suppose both the masks and
```
                         c_j=G_(j+1)−2G_j
```
are eventually periodic. Let their common period be L, and let w_s=b or b/2 be the number of marked gaps at phase s. Define the unique positive periodic solution of
```
                    δ_(s+1)=2δ_s−c_s
```
on phase indices mod L. Then the following weighted drift must vanish if the infinite train is admissible:
```
                    Γ = Σ_s [(b−w_s)C − w_s δ_s] = 0.
```
If Γ does not vanish, the period-boundary addresses alone fill *every prime wheel outside a finite set*. This is stronger than finding a single obstructing prime, and does not use a prime-gap estimate.

## Boundary calculation

The periodic correction gives
```
 δ_s=(Σ_(i=0..L−1) 2^(L−1−i)c_(s+i))/(2^L−1),
 G_(s+nL)=A_s R^n−δ_s,    R=2^L,
```
after the start of the periodic tail. Adding the b gaps in each block shows that the n-th whole period advances by V R^n+Γ for a fixed rational V. Thus the boundary offsets have the exact form
```
                 T_n=T_0 + V(R^n−1)/(R−1) + nΓ.
```
Fix a prime p not dividing 2(R−1) or the nonzero numerator of Γ. For h=ord_p(R) (in particular 1≤h≤p−1), the geometric term is constant on n=0,h,2h,… while the linear term advances by hΓ, a unit mod p. The first p such boundary addresses fill the wheel. Thus failure is witnessed in a finite prefix by period number (p−1)h. The original prefix and the internal addresses cannot undo it.

## Consequences for the physical train

Every full-only periodic tail has Γ<0. Every alternating-only periodic tail must have mean c_s exactly C, since summing the δ recurrence gives Σδ_s=Σc_s. More generally, if the least positive c compatible with c≡−C mod K is bigger than C, then each δ_s is bigger than C (its formula is a convex combination), and w_s≥b/2 forces Γ<0 for any mixture of masks.

In particular the numeric frozen pair with **C=10 and K=40**, starting with marks 50 and 210, has c_s≡30 mod 40 and hence c_s≥30>10. It cannot be extended by an eventually periodic pattern of masks and additive corrections, even with arbitrarily large initial transient. This does not exclude an admissible Θ(2^j) growth law with nonperiodic corrections, or a construction that permits rescaling the prefix. It is a synthetic wheel statement, not a consecutive-prime realization.
