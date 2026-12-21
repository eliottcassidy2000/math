# Thick affine rails complete at rung two through thickness p+2

Let p≥5 and R=Z[y]/(p,y)^n. Set A=R_add, and let H be its group of unit multipliers and ring substitutions. The [ordinary second rung calculation](https://github.com/eliottcassidy2000/math/blob/f23ad8abc9fcefcd81a1e038dae018b7eef25e49/research/euler-thick-affine-rails-exact-second-index-all-thicknesses.md) has finite factor K=A⋊H. [Kite's characteristic-translation argument](https://github.com/eliottcassidy2000/abstract-structures/blob/972d043ecc2a64a8cdf73255c9a1328a903da49c/abstract-concepts/thick-affine-rails-complete-at-two-through-first-scaling-collision.md) is valid for every n≥3 and proves completeness through n=p. Here the same tower first completes at rung two also for n=p+1,p+2. The proof retains both the low-degree leakage and the high-degree backfill, rather than comparing only tangent representations.

As in the source, a normalizer g of H in Aut(A), after composition with H, fixes 1 and y. It consequently commutes with y↦dy and y↦y+p, and conjugates a ring substitution to the ring substitution determined by its image on y. A primitive Teichmüller d splits A into degree classes modulo p−1. Write c_i for the diagonal coefficient at y^i (with precision p^(n−i)), so c_0=c_1=1.

## At n=p+1

The only off-diagonals can be a·p^(p−1) from y^(p−1) into 1, and b·p^(p−1) from y^p into y; the reverse entries are excluded because 1 and y are fixed. Since g fixes y² up to its diagonal scalar c₂, the conjugate of y↦y+y² sends y to y+c₂y². Compare the two resulting actions on y^(p−2). The image under that conjugated substitution of g(y^(p−2)) starts in degree p−2≥3, but the other side has constant and linear leaks given by (p−2)a and binom(p−2,2)b, respectively, times p^(p−1). Both binomial coefficients are p-units. Thus the leaks vanish at their respective precisions. Now g is diagonal, and commuting with y↦y+p gives c_i≡c_(i−1) mod p^(n−i) whenever i is a p-unit. This forces c₂=1 and every coefficient through p−1. At i=p use y↦y+y² (now commuting): its action on y^(p−1) has coefficient p−1 on y^p, forcing c_p=1.

## At n=p+2

The only additional same-weight pair consists of degrees 2 and p+1. The possible new entries are a high backfill u·y^(p+1) in g(y²), and a low leak e·p^(p−1)y² in g(y^(p+1)). In particular the conjugate of y↦y+y² now sends y to y+c₂y²+u·y^(p+1), still with zero constant term. Applying the conjugation equation to y^(p−2) again makes the right side start in degree p−2≥3. The constant, linear and quadratic leaks of the left side have coefficients p−2, binom(p−2,2), binom(p−2,3) multiplying a,b,e. These are −2,3,−4 mod p, all units, so all three leaks vanish. This also covers p=5: then p−2=3 and the degree-3 term is still uncontaminated.

The remaining backfill u is killed by two different coefficients of one affine comparison. In g((y+p)²)=(g(y²))(y+p), compare the constant and y terms, respectively. They give

    c₂−1 ≡ −u·p^(p−1)  (mod p^p)
    2p(c₂−1)+u(p+1)p^p ≡ 0  (mod p^(p+1)).

Substitution yields u(p−1)p^p≡0 mod p^(p+1), hence u=0 mod p, which is its entire precision. Then c₂=1. The remaining g is diagonal; y↦y+p fixes the chain except at i=p, where y↦y+y² gives c_p=1 just as above. The affine test at p+1 is again a unit test, so c_(p+1)=1. Therefore the linear normalizer is exactly H.

Because A is characteristic, any ordinary automorphism of K now reduces to the identity on A after inner conjugation. Faithfulness forces identity on H modulo A, and comparison of the residual translation cocycle with the central scalar −1 makes that cocycle inner (division by 2 is available). The same scalar and faithfulness give centerlessness. This proves completeness of the ordinary second rung, not just a relative normalizer calculation; the previous strict jump gives the first-complete claim. Nothing here decides thickness p+3 or above, or gives a finite-seed halting encoding.
