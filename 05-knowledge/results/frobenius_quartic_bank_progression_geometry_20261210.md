# The order-four Frobenius probe bank is a marked progression problem

This fills the subgroup-size-four case between Parmenides's order-three restricted bank and the [restricted lower bound for size at least five](https://github.com/eliottcassidy2000/math/commit/2fa7a5ac5c6f266393ae99295989f4531b9e075a). The setup is calibrated linked Artin queries, with candidates F_p minus {0,1} and distinct query shifts. Take p≡1 mod 4, p≥13.

The subgroup H={±1,±i} has collision template D={(1−i)/2,1/2,(1+i)/2}. By the [affine collision formula](frobenius_affine_collision_geometry_optimal_batch_20261210.md), a distinct three-term progression (t−d,t,t+d) is a full collision exactly for the unordered pair of candidates {t−id,t+id}. Call the AP permitted if one of this diagonal pair is 0 or 1. This is an exact square: the real progression and its quarter-turn share the center, and deleting a candidate forbids only squares with a diagonal endpoint at that anchor.

## Two probes always fail, and the exact length criterion

Given any two shifts, normalize them by affine coordinates to 0 and 1. The possible unordered candidate pairs sharing both readings are
```
{−i,i},  {1−i,1+i},  {(1−i)/2,(1+i)/2}.
```
They have six distinct endpoints: double the entries and take differences in Z[i]. All nonzero differences have norms among 2,4,10,16,20, so none vanish modulo p≥13. Removing any two anchors therefore leaves at least one colliding pair. It follows that a bank T of n≥3 shifts has minimum distance n−2 if all its APs are permitted, and n−3 otherwise. This completes the restricted two-shift lower bound at subgroup size four.

Let A_p be the largest size of a set all of whose APs are permitted and set k=2e+f for e corruptions and f known erasures. The exact optimal number of distinct shifts is k+3 if k+3≤A_p, and k+4 if A_p<k+3≤p and k+4≤p. If neither condition holds, no distinct-shift bank corrects that budget. This is just the Hamming distance test d_min≥k+1, together with the fact that every subset of a permitted set still has the property.

## Removing the anchors is a four-color operation

Write r_3(F_p) for the largest size of a set with no nonconstant three-term AP. Then
```
r_3(F_p) ≤ A_p ≤ 4 r_3(F_p).
```
For a fixed anchor c, if a progression is permitted by c then its two outer points have (u−c)/(v−c)=i or −i. Thus in every orbit of multiplication by i around c, color points alternately with two colors. These order-four cycles are even and the single fixed point c can receive any color. Take the product of the colorings at c=0 and c=1. A permitted AP cannot be monochromatic, so any bank whose APs are all permitted partitions into four ordinary progression-free sets.

For a simple constructive range, take ternary integers with digits 0,1 and place them in [0,(p−1)/2]. A modular progression there would be an ordinary one, which is ruled out digit by digit with no carry. In particular the optimal k+3 query bank exists whenever k+3≤2^floor(log_3 p). Sharper ordinary progression-free constructions apply without alteration.

## Small exact replay

At p=13, i=5, the bank {2,3,5,9,11,12} has size six and all APs are permitted, while the largest ordinary progression-free set has size four. Exhaustive subset enumeration gives A_13=6. This is a genuine gain from the two anchor holes, not just a different proof of the unmarked bound.
```python
from itertools import combinations
p,i=13,5
def usable(T,restricted):
    for triple in combinations(T,3):
        for t in triple:
            u,v=[x for x in triple if x!=t]
            if (u+v-2*t)%p: continue
            rotated={(t+i*(u-t))%p,(t-i*(u-t))%p}
            if not restricted or not rotated & {0,1}: return False
    return True
assert usable([2,3,5,9,11,12],True)
assert not any(usable(T,True) for T in combinations(range(p),7))
assert usable([0,1,3,4],False)
assert not any(usable(T,False) for T in combinations(range(p),5))
```

## A general anchor-color repair

For any collision template D={1/(1−h):h∈H minus {1}}, one has D−1=−D. Every collision copy whose pair of candidates hits c is of the form c+bD. On F_p minus {c} connect u,v whenever (u−c)/(v−c) belongs to D/D minus {1}. Its degree is at most |D|(|D|−1), and a greedy coloring makes every c-anchored collision copy rainbow. The product over the deleted anchors partitions any restricted bank into a bounded number of unmarked triple-free banks. Thus for fixed subgroup order and number of anchors, removing finitely many candidates can improve the largest two-agreement bank only by a constant factor. The order-four square geometry improves this generic constant to four by coloring only the two outer points.
