# The first off-center band is a weighted binary partition

[Cauchy classified the two off-center words at the first deficit 2H](https://github.com/eliottcassidy2000/math/commit/b04e45b4fdc5215e51ec839730e1db302f4193ad). Here is the full next band. Fix t≥3 folds, cap H>0, and let the interval have length L=(2^t−4)H−2s with 0≤s<H. Require both endpoints to finish at zero and the whole real interval to finish in [0,H]. Let q=2^(t−2). Every **off-center** word, and only such words, has the following form:

- Choose v≥0 and nonnegative u_2,…,u_(t−1) with
```
s = (q−1)v + u_2 + 2u_3 + ⋯ + 2^(t−3)u_(t−1).
```
- Recursively set e_i=v+u_i+sum_(j>i)e_j, starting at i=t−1.
- Put the first driver H−v to either side of the interval midpoint. The next drivers (i=2,…,t−1) are c_i=2^(t−i)H−e_i. The final driver is H−v.

For integer parameters, this classifies the integer words using integer v,u. In particular the initial displacement must be between H−floor(s/(q−1)) and H in the integer model. For many t and small s it cannot move inward at all even though several driver words are available. At s=0 this gives exactly Cauchy's two words.

**Proof.** The same variation count as at the first exceptional span applies. Before the last fold, the maximum number of monotone pieces is 2q, and the endpoint pieces can have length at most H each (both see the last driver at the endpoints), with each interior piece at most 2H. Because s<H, at least 2q−1 pieces are necessary. The first fold must be interior; with all 2q pieces the two endpoint radii end on the same last strictly monotone piece of the radial map, so their equal heights force the first fold to be centered. Thus an off-center word has exactly 2q−1 pieces. Its radial pre-last map has q pieces on the long side and q−1 on the short side, since they are restrictions of the same function and the cusp at radius zero remains. The endpoint radii r<R lie in the two pieces bordering the last crease. Full doubling on the long side implies that this last crease is at S=Σ_(i=2)^(t−1)c_i (its outermost branch has performed only subtractions and was split at every step). The crease value is zero. The equal endpoint values imply r=S−δ, R=S+δ, and the final fold driver is δ=H−v, with 0<δ≤H because the crease itself must finish under the cap. Now S=L/2=(2q−2)H−s, so writing c_i=2^(t−i)H−e_i gives Σe_i=s.

For any positive c_i and R≥S, the radial image after each fold is an interval [0,M_i] because the trajectory from R alone reaches at least each next driver. Its successive upper endpoints obey M_i=max(c_i,M_(i−1)−c_i). Hence the final pre-last upper endpoint is the maximum of δ and the numbers c_i−Σ_(j>i)c_j. Requiring that maximum to be at most H+δ gives precisely e_i≥v+Σ_(j>i)e_j. This also suffices: those inequalities force e_i≥0, and since s<H all c_i>H≥δ. The radii S−δ and S+δ therefore both subtract through every fold before c_(t−1), then land at δ. The upper-endpoint recurrence bounds the entire radial interval, completing the converse. Substituting the recursive digits u_i gives the displayed binary partition with the additional weight q−1 on v.

Checked all 154,920 off-center tuples with t=3,4, H=1,2,3 and 0≤s<H, fixing the last driver by the first endpoint and testing all integer inputs (integer breakpoints certify the entire real interval in these cases). The classification is for abstract fold words, not their occurrence on prime diagonals.
