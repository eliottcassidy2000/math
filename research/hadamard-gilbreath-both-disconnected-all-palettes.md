# Both shores disconnected: sharp crown capacity for every palette

This extends the [four-color all-width calculation](https://github.com/eliottcassidy2000/math/blob/d2ff8f5c89d171f333697312fc2652709bd716d7/research/gilbreath-crown-both-disconnected-four-palette-all-width.md) and the [palette charge theorem](https://github.com/eliottcassidy2000/math/blob/599e4f230181dfec444b8e9956e62afe7933d2c0/research/gilbreath-crown-global-full-palette-law-colored-incidence.md). Inventories of width K on m colors are incompatible when some coordinate sum exceeds K, the zero condition in the strict crown. Take closed shores under common incompatibility neighborhoods, both disconnected in the unit-transfer graph, and let q be the exact number of forbidden colors on the rectangle. The hidden ranks and independent edit capacities are in the same marginal quotient as in the linked notes.

**Theorem.** For all m≥4 and 3≤q≤m, both-disconnected rectangles of positive capacity are possible exactly when K≥2q−2. With L=K−2q+2 and T(w)=binomial(w+m−1,m−1), the sharp capacity is
```
max_{w+v=L} T(w) (T(v)+q−2).
```
The construction attains every split in this formula integrally. No prime adjacency assertion is involved.

## Upper bound

Let N=r+s be the number of translated-simplex components, r,s≥2. Put δ=N−q−1≥0 by the palette theorem. The total free width is at most L−δ, proving the minimum-width obstruction. A monochromatic vertex exists by the properly colored cycle obstruction and Yeo's theorem. Every monochromatic component is a high-color simplex; it loses at least one hidden rank from its ordinary number of points. If there are a monochromatic row components and b monochromatic column components, concentration of widths therefore bounds the two ranks by
```
T(W_A)+e_A, T(W_B)+e_B,  e_A=r−1−a, e_B=s−1−b.
```
Here we sum the individual rank losses on the monochromatic high-color simplices, as in the fixed-color rank lemma in the four-color proof. Distinct monochromatic components on a shore disallow twins; using all of their losses does not require independence between their images.

If δ≥1, e_A+e_B≤q+δ−2. One unit of width absorbs at least m−1≥q−1 extras on its shore. If the larger extra is at most q−2, absorb the smaller entirely: it is at most (q+δ−2)/2≤δ(q−1). If the larger exceeds q−2, the total number of extras to absorb (everything smaller and the excess of the larger) is at most δ, and at most one unit per extra always suffices. In both cases the product is bounded by the claimed scalar maximum.

If δ=0, the proper spanning tree uses every one of the q colors exactly once, because each color in the graph is assigned to some eliminated vertex. All colors in the complete bipartite component matrix form stars. Indeed, if l_i is the matching number and p_i the number of incident vertices of color i, its lower-coordinate mass is at least l_i(K−1)+p_i: sum along the matching, then give every remaining incident vertex one unit. If any color failed to be a star, Σl_i≥q+1=N, and Σp_i≥2N+q−4>N by the palette incidence inequality. This contradicts the available mass NK.

Monochromatic row and column vertices cannot coexist: their meeting edge forces the same color, then that color has two disjoint edges. By symmetry put all a≥1 monochromatic components on the left. Of the (r−1)(s−1) non-tree edges, at most a(s−1) belong to stars centered at those monochromatic vertices. Every other non-tree edge belongs to a star with a nonmonochromatic center. Such a center can have at most K−1 in that color, so its opposite endpoint needs at least two. That endpoint is not incident to the unique tree edge of the same color (the edges share only the center). Thus this costs an extra unused coordinate unit, beyond the palette minimum. Distinct such edges charge distinct vertex/color pairs. We get
```
W_A+W_B ≤ L−(r−1−a)(s−1).
```
Spend r−1−a of those saved units on the left to absorb its extras. The right has at most s−1≤N−3=q−2 extras, giving the sharp bound.

## Attainment

Use one color A and q−1 other colors B_i. For w+v=L distribute v=Σv_i. The left is the pure point Ke_A and a translated simplex with lower B_i coordinates v_i+2 (all other lower coordinates zero) and width w. The right has q−1 components, with lower A=1, lower B_i=K−v_i−1 and width v_i. Their color matrix has first row B_1,…,B_(q−1) and second row all A. These are exactly the closures: against the main left simplex, a fixed right inventory must use one forbidden color across that connected simplex, and against the pure point it needs A≥1. Against each connected right simplex, a left inventory other than Ke_A cannot use A and therefore needs B_i≥v_i+2. The displayed regions are disconnected: distinct right high-color thresholds sum to at least K+2, and the pure left point is at transfer distance at least 2(q−1) from the main component.

The main left simplex has at least two positive lower coordinates, so its addresses split off integrally by the face argument of the four-color proof. The pure point reads zero. On the right, over any coefficient field, an additive marginal function supported on those components vanishes on the A=0 face and hence depends only on A. For any fixed A=t there is an inventory outside every component: distribute K−t among the B_i below their thresholds. The sum of these caps is (q−2)K+w≥K−t. Therefore no nonzero additive marginal can be supported on the right. This works in every characteristic, giving integral independence in the saturated marginal quotient. Concentrate v in one component; the other q−2 are live singletons.

Finite sanity check: enumerated both closure directions on 50 constructed rectangles, q=m=3 through 7 and every split at widths K=2q−2 through 2q+1. This verifies the construction, not the upper bound (proved above). The new ingredient is counting unused named coordinates in the non-tree stars, not treating disconnected components as exchangeable.
