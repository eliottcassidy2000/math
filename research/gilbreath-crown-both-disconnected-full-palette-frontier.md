# Full palette capacity of both-disconnected zero crowns

The same component-tree mechanism closes every remaining palette size, extending [the four-palette all-width proof](https://github.com/eliottcassidy2000/math/blob/d2ff8f5c89d171f333697312fc2652709bd716d7/research/gilbreath-crown-both-disconnected-four-palette-all-width.md).

Let m≥4, 3≤q≤m be the number of forbidden colors, and require both *closed* shores to be disconnected. Write L=K−2(q−1), T(w)=binomial(w+m−1,m−1). Positive capacity is impossible for L<0. Otherwise the exact capacity is
```
max_{w+v=L, w,v≥0} T(w)(T(v)+q−2).
```
The maximum can be found by checking at most three v values: 0,1 (if allowed and w≥v), and floor(L/2). The q=2 law continues to be the separate [balanced T(w)T(v) formula at total K−3](https://github.com/eliottcassidy2000/math/blob/880ce8bf6538f49ca9205ffbd4a76cc692d5a826/research/gilbreath-crown-both-disconnected-two-three-palette-exact.md), and q=1 cannot have both closed shores disconnected.

## 1. Extra components are paid by free-width increments

Use the all-palette tree theorem, writing N=r+s, r,s≥2, δ=N−q−1≥0. Its width budget gives W_A+W_B≤L−δ. This immediately rules out L<0. A monochromatic component exists by Yeo's theorem, so ordinary concentration minus its one rank loss gives shore rank bounds T(W_A)+e_A,T(W_B)+e_B with nonnegative e_A,e_B totaling at most N−3=δ+q−2.

For δ≥1, width can absorb every necessary extra while retaining at most q−2 extras on a single shore. If the larger extra count is ≥q−2, absorb the smaller and the larger's excess above q−2, costing at most δ increments even at one extra per increment. If the larger count is <q−2, absorb the smaller in one increment (unless already zero): each increment increases T by at least m−1≥q−1. The total width after expenditures is ≤L, giving the asserted product bound.

## 2. Minimal component count: stars or one active corner

At N=q+1, the proper spanning tree uses each of the q colors exactly once. Every color class is a star. Otherwise it contains a matching of size≥2; take a maximum matching of size l_i in each color, with p_i incident vertices. Its corresponding lower-coordinate masses sum to at least (K−1)l_i+p_i since matched edges charge K+1 and every other incident coordinate is positive. Summing all colors yields a lower mass bound (K−1)Σl_i+Σp_i. If Σl_i≥N, the palette incidence inequality Σp_i≥2N+q−4>N (N≥4,q≥3) would make this greater than NK, impossible. Since the proper spanning tree ensures Σl_i≥N−1=q, each l_i=1. A bipartite graph with matching number1 is a star.

If any repeated color star is centered on a nonmonochromatic vertex, choose an edge of that star not in the proper tree. At its noncentral endpoint this color is unused by the tree (which uses that color once). The center has another positive lower-coordinate entry, so its repeated-color coordinate is≤K−1. The unused opposite coordinate is then≥2, one greater than the incidence minimum. The exact integral charge identity gives the stronger total width ≤L−1. One increment absorbs the smaller extra count completely (it is ≤q−2<m−1); the retained extras are at most q−2. This yields the bound.

Otherwise every repeated color star is centered on a monochromatic component. Such a star includes every opposite vertex, because the center is monochromatic. All monochromatic components lie on the same shore: opposite monochromatic vertices must have the same incident color, and with r,s≥2 these two full stars would contain a matching of size2, impossible. Let that shore have r vertices of which t are monochromatic. The remaining (r−t)s edges are globally singleton colors, since any repeated color is centered at a monochromatic component. The number of colors is therefore
q=t+(r−t)s=r+(r−t)(s−1).
But N=q+1 means q=r+s−1, so r−t=1. There is exactly one nonmonochromatic component on this shore. After each of the t monochromatic components loses at least one hidden direction, its rank is bounded by T(W_A)+r−1−t=T(W_A). The other shore is bounded by T(W_B)+s−1≤T(W_B)+q−2. Their widths total at most L, proving the desired upper bound in the final case.

## 3. Integral attainment for every width split

Use color A as guard, and q−1 other marked colors B_i. Write v=Σv_i, choose w+v=L. Left main simplex has lower coordinates A=0,B_i=v_i+2 and all others zero, hence free width w. Add pure Ke_A as a second component. Right shore is the union, for each i, of the translated simplex with lower coordinates A=1,B_i=K−v_i−1, all others zero, hence free width v_i. The component color matrix has one row B_1,...,B_(q−1) and a constant A row. Each cell has designated lower-coordinate sum K+1. Closure follows as in the four-palette proof: a nonpure left candidate must meet each B_i threshold, and a right candidate must meet A≥1 and one high B_i threshold. The left main simplex has at least two positive lower coordinates, and every address is integrally independent by the two-zero-face argument. The guard reads zero.

On the right, an additive function supported on its components vanishes on A=0, hence depends only on A after removing a common slope. At every A=t there exists some inventory outside the components: distribute the remaining K−t units below the B_i thresholds, whose combined cap is Σ(K−v_i−2)=(q−2)K+w≥K−t. With unused colors this is even easier. Thus all such additive functions vanish, over every field. The saturated marginal presentation makes all right addresses simultaneously independent integrally. Their ranks are T(w) and ΣT(v_i). Concentrate all v on one of the q−1 components to obtain T(v)+q−2. This attains every width split.

## 4. Three-candidate scalar optimization

Write b=q−2. Since (T(v)+b)/T(v) decreases strictly, a maximizing split can always use v≤w. For n≥3, 
(T(n)+b)/(T(n−1)+b) > T(n+1)/T(n),
because the cross-product difference equals
T(n)(m−1)/(n+1)·(T(n)/(n+m−1)−b),
and T(n)/(n+m−1)≥m(m+1)/6>m−2≥b for n≥3,m≥4. Thus whenever v≥2 and w≥v+2, transferring one unit from w to v strictly increases the product. If v≥2, the balanced floor L/2 wins among these splits; v=0 and1 are the only additional candidates. This gives a fixed three-point optimization independent of width or color count.

At K8 the m5 disconnected palette ladder q=2,3,4,5 is 525,240,45,4, independently verified by the slope graph closure census. For q=5 the height boundary K=8 is now exactly four live singleton directions. The result makes the succession of pure, one-live, two-live, and q−2-live off-main marks part of the same integral tree law. It joins the old Ferrers hidden-bit and K4 source/sink dictionary with the higher-dimensional simplex, and completes every zero-rectangle palette frontier (m≥4). It is still a finite support result, not prime-tape realization.
