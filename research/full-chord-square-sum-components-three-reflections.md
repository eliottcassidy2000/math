# Three square reflections connect the main full-chord component

In [Neményi's graph](full-radius-chord-gauss-square-sum-leaves-and-poset-obstruction.md) an edge on [1,R−1] joins distinct x,y if x+y is square, x+y>R, and x²+y²≤R². Let k=floor(sqrt(R))+1, s=k², t=(k+1)², u=(k+2)², a=t−s, b=u−t. Put L_z=ceil((z−sqrt(2R²−z²))/2) and I_z=[L_z,z−L_z]∩Z.

**Theorem.** For all R≥257, I_t induces one connected subgraph, already using the first three square labels. At R=256 it fails even with all available labels. Outside I_t there are exactly a attached fringe leaves, L_t−L_s−a detached single-edge components, and R−1−|I_s| isolates. Radius 1440 has 77 attached fringe leaves and two detached edges. The 79 low-fringe sites counted previously are not all attached.

## Three reflections and the fringe

The support intervals are nested, since the lower endpoint increases with slope ≥1 before rounding and the upper decreases. On I_z the rule is x↦z−x, omitting a loop at a fixed point. For x,x+a in I_t, apply the s-reflection then t-reflection; the intermediate s−x is itself in I_t. A fixed reflection can be skipped. So every residue class mod a is connected within I_t. Likewise x→x+b is available whenever x,x+b lie in I_u. If |I_u|−b≥a, each residue mod a has a b-link, and gcd(a,b)=1. For R≥400, u≤R+6sqrt(R)+9≤1.3225R implies |I_u|≥R/2−1≥a+b. The exact check below handles R=257,…,399 and exhibits the failure at 256 (no fourth square is available there).

Let d=L_t−L_s. The low fringe has d sites, and the upper has d−a because (s−L_s)−(t−L_t)=d−a. A low site x is reflected into the upper fringe iff x<L_t−a, giving d−a detached edges. The remaining a low sites attach to I_t; the detached edges already use the entire upper fringe. All later square ranges lie inside I_t; the possible first-slice fixed point lies inside I_t as well (as in Neményi's lower-front proof). At 144 the same fringe count is 27 attached sites and 16 detached edges, but only attachment to I_t, not to a single main component, is asserted.

## The rare seventh detached edge

The attached band grows as 2sqrt(R), but the detached count is bounded. For z=R+δ define
```
g_R(δ)=δ²/(R−δ+sqrt(R²−2Rδ−δ²)).
```
The unrounded lower endpoint is δ+g_R(δ). On a square rung put v=1−(R−(k−1)²)/(2k−1). Uniformly in the rung the first two corrections are 2v²+O(1/k) and 2(v+1)²+O(1/k). Away from finitely many limiting ceiling jumps the detached count equals ceil(2(v+1)²)−ceil(2v²), yielding its limiting distribution for uniform v∈[0,1]. Exactly 2,3,4,5,6 have positive limiting density.

**Seven still occurs at exactly nine radii on every sufficiently large square rung.** Write R=(k−1)²+j. For fixed z the correction g_R(z−R) decreases with R, since its derivative is 1−R/sqrt(2R²−z²)<0. The inequality g_R(δ)>c is equivalent to δ²>2c(R−δ)−2c² when R−δ−2c>0, as holds here for large k. At t and c=8 the comparison difference is (96−8j)k+j²−32j+112, so the transition is between j=11 and 12. At s and c=2 it is (12−4j)k+j²−6j+1, with transition between j=2 and 3. At j=0 the t correction is below 9 and s correction below 3 for large k (substitute in the same comparison). So j=3,…,11 have ceilings 9 and 2. The alternative 8 and 1 is impossible: near v=3/4 the first correction is already greater than 1 and the second below 7, and both corrections increase with v. Any other pair giving seven or more is excluded by these monotone threshold comparisons.

## Reproducible finite check

```python
from math import isqrt
def I(R,z):
    L=(z-isqrt(2*R*R-z*z)+1)//2
    return L,z-L
def connected(R):
    k=isqrt(R)+1
    s,t,u=k*k,(k+1)**2,(k+2)**2
    lo,hi=I(R,t)
    if u*u<=2*R*R:
        U,V=I(R,u)
        if V-U+1>=u-s: return True
    seen={lo}
    stack=[lo]
    while stack:
        x=stack.pop()
        for z in [s,t,u]:
            y=z-x
            if lo<=y<=hi and x*x+y*y<=R*R and y not in seen:
                seen.add(y)
                stack.append(y)
    return len(seen)==hi-lo+1
assert not connected(256)
assert all(connected(R) for R in range(257,400))
```

This does not imply a spanning path even in the main component, and does not apply to the original square-sum graph. [The two-slice path stitches](literal-radius-chord-two-slice-square-sum-stitch-floor.md) require preserving named endpoints, which these short translations do not claim to do. Lateral archive moves: [polygon interval parity](https://github.com/eliottcassidy2000/math/commit/e4457d55628f9e3d1b4cf3b907ad7b55885cb77b), [Pell denominator rounding](https://github.com/eliottcassidy2000/math/commit/a5ee546100586f33eabbe991d25927cefaa2547c), and [the knight-tour ring weave](https://github.com/eliottcassidy2000/math/commit/9f5abf3a3b675219e5303b478c4c017ce6c26b77).
