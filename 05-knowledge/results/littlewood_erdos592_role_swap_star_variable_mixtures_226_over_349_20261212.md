# Variable mixtures repair the Darby role-swap star at 226/349

2026-12-12. Improves the [111/172 pinned-mixture repair](https://github.com/eliottcassidy2000/math/blob/9eca3c4b0b4ffa53dda8ea9f9482291887ae558a/05-knowledge/results/littlewood_erdos592_role_swap_star_wasserstein_repair_109_over_172_20261212.md). The two cones are the actual [Darby role-swap star](https://github.com/eliottcassidy2000/math/blob/cab6bef115d3be713f236de2e5d591246b8f83bf/05-knowledge/results/euclid_erdos592_actual_nested_shift_cone_overlap_20261212.md), in the source-fan orientation. The outer ordinary cone and inner ordinary tail may each use any mixture of balanced ordered three- and four-tag rules. The inner special row is arbitrary within the spreadable tagged model. For the infinite role-swap interface, the exact best uniform retention within this class is **226/349 ≈ 64.76%**. The construction restricts to every finite named two-cone union with these overlaps. This is neither an unrestricted two-cone upper bound nor a full-graph capacity bound.

## Upper bound within the class

Write p for the outer weight on three tags. Its ordinary spoke retention S(p), maximal ordinary link retention L(p), and expected value G(p) of the upper special-row function evaluated at the outer fan omission rate a are
```
S(p) = 5/8 + p/24,
L(p) = 11/16 − (25/432)p,
G(p) = E[g_3(a)] = 25/96 + (125/2592)p.
```
For the last line, at K=3 the nonzero omission rates are 1/3, 2/3, 1, with masses 1/3, 2/9, 1/9, giving E g₃=25/81. At K=4 the nonzero rates are 1/4, 1/2, 3/4, 1, with masses 4/16, 3/16, 2/16, 1/16, giving 25/96. The rate zero has g₃(0)=0.

Suppose uniform retention ρ is feasible. Necessarily S(p)≥ρ, so p≥24ρ−15, and the mean inner ordinary omission m_in is at most 1−ρ. For a coupling of the outer **allowed** fan rate a and inner proposed fan rate b, put d=E[(b−a)_+]. The shared edges survive with probability at most L(p)−d, by their joint retention frequency. Any further deletion from the outer allowed graph can only make this upper bound weaker, not invalidate it. The inner special links survive with probability at most
```
m_in + E[g_K(b)] ≤ 1−ρ + G(p) + d,
```
because g₄≤g₃ and g₃ is increasing and 1-Lipschitz. The g₄≤g₃ inequality follows at the union of their mesh points and hence between them. Adding the two bounds eliminates d:
```
3ρ ≤ 1 + L(p) + G(p) = 187/96 − (25/2592)p.
```
The coefficient of p is negative. Substituting its smallest possible value 24ρ−15 yields ρ≤226/349. The proof uses the infinite star, where empirical rates are legitimate even for couplings with arbitrary dependence between the two proposals.

## Attainment

Use three-tag weight p=q=189/349 for both ordinary parts, so their spokes keep 226/349 and ordinary allowed links keep 229/349. The outer fan contains mass 123/349 at a=0 and 40/349 at a=1/4. Move mass **12/349 from rate 0 to rate 1/4**, leaving all other rates alone. This costs d=3/349. Both rates are neutral between g₃ and g₄, and the neutral total 163/349 can accommodate the required inner four-tag weight 160/349. Use the maximizing upper-tag selection for the inner special row. The move raises E g₃ by d, because the slope is one on that interval.

Consequently the mixed inner link retention is
```
123/349 + 100/349 + 3/349 = 226/349,
```
where 100/349 is G(189/349). The inner proposal keeps each shared spoke with probability 229/349−3/349=226/349. Sample the common bits using the same uniforms at the coupled rates; the inner retained bits are a subset of the outer allowed bits since b≥a. Every shared edge thus retains exactly 226/349. As usual, condition the rest of each proposal on its full shared sequence and retain the agreed bits. All named triangles are local to one cone, so no triangle is introduced by gluing.

The actual new lower bound does not require imposing a common 28/43 marginal on the proposals. It chooses slightly smaller ordinary-spoke marginals in exchange for headroom on the ordinary links and uses that headroom on the role-swap interface. The unrestricted ordinal problem remains open.

## Rational replay

```js
const ok=x=>{if(!x)throw Error("variable mixtures")};
const D=349n,p=189n,r=226n,L=229n,G=100n;
ok(15n*D+p===24n*r);             // ordinary spokes
ok(297n*D-25n*p===432n*L);       // ordinary links
ok(675n*D+125n*p===2592n*G);     // outer fan g₃ average
ok(7776n*r===5049n*D-25n*p);     // upper bound saturates
ok(p/3n+5n*(D-p)/8n===163n);     // neutral mass
ok((D-p)===160n&&163n>=160n);
ok(L-3n===r&&123n+G+3n===r);
console.log("226/349");
```
