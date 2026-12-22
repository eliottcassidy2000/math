# Four marks at 496: a shared exact deviation budget

This narrows the witness search at the [496-digit lower bound](https://github.com/eliottcassidy2000/math/blob/521521dab0fc3b086c2113d39e7395330afa94fc/research/principia-four-hasse-marks-integral-length-lower-496.md). It does not prove a witness at 496. Keep b=83521, D=1419922 and length 496. Use the cubic through (47,171,324,448) on the geometric weights w_j=(64/81)^j/81, and denote its residual by R_j. Let g be the integer lower carry envelope from b. The earlier integral-envelope argument gives upper bound U with 83521 < U < 83521.006491.

In fact every putative witness must pay the following exact single budget:
```
 sum_(j=1)^46 (64 R_(j-1)-81 R_j)(y_j-g_j)
 +64 R_46(y_47-g_47)
 +sum_(j=47)^495 |R_j|(D-sign(R_j)e_j) = U-b.
```
Every term is nonnegative. This is an equality for every witness, not just a one-sided digit test: subtract its weighted sum from the envelope and box contributions defining U. In particular the first 30 carry excesses sum to at most 1662. The following whole blocks each have a common preferred digit sign, and their total shortfall from that sign's full cap is bounded as follows:
- 60 through 130: negative sign, shortfall at most 184147.
- 220 through 280: positive sign, shortfall at most 578083.
- 470 through 495: positive sign, shortfall at most 484989.

These are **total** caps, not per-column bounds. The intervals compete for the same budget. For example in the first block the mean digit exceeds −D by at most 184147/71. The inequality is a way to restrict candidate correction sites before applying Kaczynski's cubic packets; it does not assume independently legal exchanges can be composed.

```python
from fractions import Fraction as F
from math import prod
L,D,b=496,1419922,83521
V=(47,171,324,448)
w=[F(64,81)**j/81 for j in range(L)]
R=[w[j]-sum(w[k]*prod(F(j-t,k-t) for t in V if t!=k)
            for k in V) for j in range(L)]
m=[64*R[j-1]-81*R[j] for j in range(1,47)]
assert min(m)>0 and R[46]>0
g=b
U=0
for j in range(47):
    h=-((D-81*g)//64)
    U+=R[j]*(81*g-64*h)
    g=h
U+=D*sum(map(abs,R[47:]))
gap=U-b
assert 0<gap<F(6491,10**6)
assert gap//min(m[:30])==1662
for i,j,sg,n in [(60,130,-1,184147),(220,280,1,578083),(470,495,1,484989)]:
    assert all(sg*x>0 for x in R[i:j+1])
    assert gap//min(abs(x) for x in R[i:j+1])==n
```

Archive transfers: the [mod-6 scaffolding audit](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/collatz_mod6_20260917_scaffolding_audit.md) suggests stating the conservation budget as an identity before optimizing it; the [quartet port tests](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/mac_lane_six_functions_quartet_ports_20261208.md) motivate keeping the prefix-to-tail boundary term rather than burying it in the slack; the [19/37 signed rail comparison](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/prime_geometry_19_37_signed_rails_20261208.md) suggests separately checking the actual sign across each block, rather than inferring it from a count. The model remains unrestricted carry words, not the pinned phase.
