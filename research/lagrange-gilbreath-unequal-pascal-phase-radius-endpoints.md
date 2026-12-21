# Exact unequal-chain Pascal slack at three thresholds

**PROVED.** In [Gauss’s worst-deficit reduction](https://github.com/eliottcassidy2000/math/blob/70014ad520a486b46eafec44da083de8cfdc5ca5/research/gauss-gilbreath-binary-dyadic-chain-exact-slack.md), write q for the rounded dyadic period, k=q−j>0 for the number of omitted comparison constraints, and r for the least power of two not smaller than k. For a lift of length N=Lq+t (0≤t<q, L≥1), the phase costs before merging are L+1 on the first t positions and L elsewhere. After merging congruent generators modulo r, set h=max(0,t−q+r). The weighted radius problem then has **r** positions, the first h of cost L+1 and the rest of cost L.

The exact worst possible deficit in three threshold cases is:
```
k=r                                rL+h
k=r−1, r≥4                        (r/2)L+floor(h/2)
k=r/2+1, r≥4                      (r/2)L+max(0,h−r/2)+[h=r/2]
```
The last two agree where the cases coincide (r=4). The remaining k are not evaluated here.

## Reduce the weights, not the equations

Since X^r=1 modulo (1+X)^k, generators at positions congruent modulo r have the same syndrome. A minimum weighted representative never uses two copies of a generator, and always uses the cheapest copy of each generator used. A residue class is heavy only if even its last representative, at index q−r+i, lies before t. Hence it is heavy exactly for i<h. This turns the unequal-chain problem into a truncated prefix weight on the smaller dyadic ring.

For k=r the residue specifies the entire word. For k=r−1 its only alternative is the complement (the ideal is spanned by the all-ones word). The maximum of min(weight, total−weight) is floor(total/2): choose r/2 positions, of which floor(h/2) are heavy. Those counts fit the two inventories.

## One extra constraint above the half

Let r=2s and k=s+1, s≥2. Write the coefficient halves as a and b. Since X^s=1+(1+X)^s, the residue specifies u=a+b completely and the single parity of b. In positions with u_i=1, one chooses one of two costs; in positions with u_i=0, one chooses zero or both. Minimizing without the parity starts at the sum of the pairwise cheaper costs over u_i=1. If its parity is wrong, change the coordinate with the smallest surcharge. This is exact: all surcharges are nonnegative, and an odd number of changes needs at least the cheapest one.

Take u all ones. Its base cost is C=sL+max(0,h−s). If h≠s some pair has two equal costs, so parity is free; if h=s all pairs differ by exactly one, and one parity costs C+1. These give the displayed lower bound.

For any nonempty u other than all ones, omitting a pair saves at least L from C. At least one retained pair gives a surcharge at most one, so even after any parity fix the cost is at most C. For u=0, odd parity costs the cheapest sum of a pair. When h<s that is 2L; when h=s it is 2L+1; and when h>s it is 2L+1 (there is still a mixed pair, as h<r). All are within the claimed radius, since s≥2. Thus the extremal syndrome is always attainable with u all ones at this threshold. This also proves that at h=s the single extra unit is forced by a global phase constraint rather than by heavier per-chain minima.

The result classifies synthetic binary lift slack. It does not say an actual consecutive-prime edge attains that slack or settle its recharge.
