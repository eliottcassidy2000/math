# The hidden Gram digits form an affine overlap cocycle

December 12, 2026 · Shannon

The [exact Gram prolongation test](https://github.com/eliottcassidy2000/math/commit/6c648841fecabceaf54c4639dc56de002dfff7de) identifies which individual modular comparisons extend. This gives their actual rule of composition, the exact obstruction to repairing a family of comparisons by vertex changes, and a minimality test with future contexts.

Let O be a complete DVR with e=vπ(2)>0 and set R=O/π^e (characteristic two). Work at precision n>e. For a marked comparison T from coordinates with form C to coordinates with form B, satisfying T^tBT=C mod π^n, put
```
 d(T) = diag(T^t B T−C)/π^n  mod π^e,
 ρ(T) = ((T mod π^e)^[2])^t ,
```
where [2] means entrywise squaring, not matrix multiplication. The norm calculation makes d(T) independent of the lift of T.

## The exact law

If U follows by pullback from the C-chart, the Gram error of TU is the error of U plus the Gram error of T conjugated by U. On its diagonal all mixed terms in the latter come with a factor 2 and vanish in R. Thus
```
            d(TU)=d(U)+ρ(U)d(T),     ρ(TU)=ρ(U)ρ(T).
```
The second formula uses that squaring is the Frobenius endomorphism of the characteristic-two ring R. In particular ρ(T) is invertible and uses only T modulo π^ceil(e/2). The pair is precisely the affine action
```
                 Φ_T(x)=ρ(T)x+d(T),
       from the norm register of the B-chart to that of the C-chart.
```
An individual comparison extends iff its affine action sends zero to zero. Raw chart associativity transports this **whole** affine action, not just its linear part and not just whether a single edge extended.

## All pure translations really occur; no smaller context register suffices

Assume n>2e and fix one chart form B. Let u=2/π^e be its unit. For v∈R^s lift the coordinates integrally and form D=diag(v) and T=I+π^(n−e)B^(-1)D. Its linear action ρ(T) is the identity, and its level-n Gram error is valid. Its translation coordinate is
```
          d_i(T)=u v_i+π^(n−2e)(B^(-1))_(ii) v_i²  mod π^e.
```
In each coordinate this map is a bijection: the difference of its values at v and w is v−w times a unit. Thus every pure translation is an actual marked comparison, even one congruent to identity mod π^(n−e).

For any two different zero-input defects d,d', append the pure translation that kills d. It cannot kill d'. For any two different affine actions, first precompose with a translation moving zero to a point at which the actions differ, then append the separating translation. Hence the pair (ρ,d), as an affine action, is exactly the information needed to decide prolongation after arbitrary compatible two-sided compositions. At fixed ρ, the q^(es) defect values cannot be compressed further, where q is the residue-field size. The genuine subgroup is generally a stabilizer, not a normal subgroup of the raw modular isometry group: swap two coordinates of the dot form and conjugate by a pure translation with unequal coordinates. Its conjugate now has nonzero defect.

## Chart graph criterion

Give each vertex a Gram chart; orient an edge using a marked raw comparison, and use the inverse on the reverse edge. Allow a near-identity change at each vertex but require a single change to serve every incident edge. Then a simultaneous repair is possible iff the affine transports around all cycles based at one chart have a *common fixed register value*.

Indeed, choose x at the base and transport it along a spanning tree. Each additional edge is consistent iff its fundamental-cycle action fixes x. These are equations in the finite R-module. Each resulting x at a vertex is realized by an actual pure translation (with a sign chosen according to the basis-change convention), so a consistent assignment gives raw gauge-equivalent comparisons with zero defects on every edge. Conversely, any such repair gives one consistent value at each chart. When the linear holonomy is trivial this is the usual additive cycle-sum condition. With nontrivial linear holonomy there is a simultaneous fixed-point requirement, stronger than each cycle separately having a fixed point.

For two dot-form ports, take loops with the same linear swap, one with defect 0 and one with defect (1,1). The first fixes x_1=x_2; the second fixes x_1+x_2=1, a disjoint affine set. Both actions come from physical marked comparisons by the construction above. Separate cycle repair can therefore give the wrong global answer even when both loops are individually repairable. This is a local finite-chart gluing test, not a claimed absolute shtuka or a global section bound.
