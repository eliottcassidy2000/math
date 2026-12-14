# Three free edges at degrees eight and nine: the missing quadratic cases of Erdős #151

A free edge lies in no triangle. A safe set contains no maximal clique of the ambient graph of size at least two. Suppose there are at most three free edges, maximum degree d∈{8,9}, and n≥floor(d²/2). Then a degree-d neighborhood extends by one nonneighbor to a safe set. In particular the safe ten-set at order 40 survives **three** free edges, without an endpoint condition. Together with [Fermat's bound d≥2f+4](https://github.com/eliottcassidy2000/math/commit/f9884323b6d79aa1f143990069ad77aa9c219ba9), the three-edge result holds for all d≥8. The unrestricted [Erdős–Gallai problem](https://www.erdosproblems.com/latex/151) remains open.

We use the [two-edge marked-link atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/df7cf2217d6b46b7f95922170cc62f04dd39355a) and its strategy of bounding which neighboring full-degree sites can themselves have irregular links. With three marks, this requires counting multiplicity: a single marked site can account for two different free edges, but a simple adjacency to an endpoint of one edge cannot account for two.

## A free edge at a maximum-degree vertex

At such a vertex v let S=N(v), U=V∖N[v], and let r be the number of isolated vertices in the link G[S] (exactly its incident free edges). Remove these isolated sites. The active sites send at most (d−r)(d−1)−2ceil((d−r)/2) incidences to U. At most 3−r vertices of U are exceptional, meaning incident to a free edge into S. If some ordinary vertex sees at most one active site, it extends S safely. Otherwise the lower bound is 2(|U|−(3−r)). These bounds are strict at d=8 and at d=9 with r≥2; for r=1,d=9 equality is possible only at n=40, with two exceptional exterior vertices. There the eight active sites must form a matching, all have degree nine, and each of the 28 ordinary w meets exactly one whole matching edge: its two active neighbors must be adjacent or w would extend S safely. The exceptional exterior vertices meet no active sites.

For each matching edge ac, its seven ordinary witnesses W give N[a]=N[c]={a,c,v}∪W. If W has an edge, one endpoint safely extends S, because its only possible triangle in S∪{w} is then not maximal (the other endpoint extends it). Consequently under the no-extension hypothesis W is independent. Thus G[N(a)] is a star centered at c. Any vertex outside N[a] misses c as well (true twins), and we can choose one with no free edge into N(a), since at most three are exceptional. This vertex extends N(a) safely. This is the same equality mechanism as the [two-edge endpoint proof](https://github.com/eliottcassidy2000/math/commit/9389f2dbc08bbc909dc396f215852123a43fa64f).

## Local regular and irregular links

Now all free edges miss every degree-d vertex. For such v the link F has minimum degree one. Write e=|E(F)|, b for the number of exceptional exterior vertices, f for the number of crossing free edges, Q for their distinct endpoints in S, q=|Q|, D for the total degree deficiency of S, and E for total exterior surplus (k_w−2 at ordinary w, k_w at exceptional w, where k_w=|N(w)∩S|). As before, an ordinary w needs a link-edge witness to prevent extending S. Hence
```
b≤f≤3,   q≤D,   f≤E,   D+E+2l≤2+2b,   l=e−ceil(d/2).
```
All free edges are external to S, since F-edges lie in triangles with v. A clean exterior vertex is ordinary with k_w=2; there are at least |U|−E of them. Either endpoint of its link edge, if full degree, has an induced P₃ in its own link: v and w are nonadjacent and both meet the other endpoint. Call full-degree sites with links that are not clique unions **irregular**. Thus a clean exterior vertex uses two sites that are deficient or irregular, and if there are L such possible sites in S then
```
|U| ≤ E + (d−2)L/2.
```

The active-leaf bound from the two-edge proof is unchanged: a link leaf whose parent is not a leaf needs one degree defect or one exterior neighbor missing the parent, so at most D−q+E−f of these leaves are unmarked, and their total is at most D+E−f. If b≤1, the only possible irregular shape at l≥1 would require at least two such leaves: l≥2 is excluded by the budget, and link excess at l=1 is two (even d) or three (odd d), allowing only a triangle as a cyclic component. At most one active leaf is available when b≤1. At l=0 the even link is a matching; the odd link is one P₃ and isolated edges. In the latter case counting incidences at the two leaves minus those at the center gives d−1≤D+E, as in the two-edge proof. At d=9 this forces b=3 and equality throughout. Thus **every irregular link requires b≥2**.

It suffices to rule out each irregular v: once none exist, L≤D at all v, and the joint budget gives |U|≤b+(d−2)(2+b)/2≤3+5(d−2)/2, less than |U|≥23 at d=8 or |U|≥30 at d=9.

## Charging an irregular neighbor to a previously pinned edge

At an irregular v, L is at most D plus the number of high sites a∈S that themselves are irregular. Each such a needs at least two distinct free edges crossing its own link boundary. Since v pins f≥2 of the at most three free edges, a must see an endpoint of at least one of those f; if f=3, it must see endpoints of two distinct such edges. For the inside marks, the number of linked incidences into S is at most q+κ, with κ=Σ_(z∈S)(deg_F(z)−1)=2l+(d mod 2). For outside marked vertices, at most E−f incidences reach full-degree sites in S, because the f free incidences reach deficient marks. When b=3, the three outside endpoints are distinct; an outside incidence then pays for just one edge. We use three cases.

**l=0 (only d=9).** Equality in the leaf-minus-center count forces every exceptional vertex to see only the two leaves of the P₃, and b=f=3. The inside marks all lie at these leaves, and at least one leaf is deficient. A high irregular neighbor either sees an inside mark (only the center can) or is itself a leaf receiving an outside marked incidence (at most one high leaf can). Thus L≤D+2, giving E+7L/2≤E+7(10−E)/2≤27.5 since E≥3. This is less than 30.

**l=1.** Now κ=2 or 3 and D+E≤2b. If b=2, the incidence bound gives
```
L≤D+q+κ+E−f≤q+κ+2,   E≤4−q,   q≤f≤3.
```
For q≤2 this gives E+(d−2)L/2≤20 at d=8 or ≤26.5 at d=9. If q=3 then f=3 and D+E≥6 contradicts D+E≤4.

If b=3 then f=3, D+E≤6.
- At q=1, all free edges share the inside mark. A high irregular a must see this mark: the three outside endpoints are distinct, but E−f≤2; more importantly, if a does not see the common inside endpoint, two crossing edges would both require that same endpoint as one exterior witness, so b(a) could not be two. Thus L≤D+κ+1, and the incidence expression is at most 21 at d=8 or 27.5 at d=9.
- At q=2, let x mark two free edges and y one. Every high irregular neighbor seeing x can be counted once via deg_F(x); a high irregular neighbor not seeing x needs at least two incidences among y and the three outside endpoints. Hence their count is at most deg_F(x)+floor((deg_F(y)+E−3)/2)≤floor(κ+E/2). Here deg_F(x)+deg_F(y)≤2+κ and deg_F(x)≤1+κ. For E∈{3,4}, L≤6−E+floor(κ+E/2); the incidence expression is at most 22 at d=8 or 28.5 at d=9.
- At q=3, D=E=3. A high irregular site needs two of the inside marks, since there are no outside incidences to high sites. Thus L≤3+floor((3+κ)/2); the incidence expression is at most 18 at d=8 or 24 at d=9.

All these bounds are below |U|.

**l≥2.** The only possible case is l=2,b=f=3,q=D=1,E=3: b≤2 would force D+E≤2, while b=3 forces D+E≤4. The three edges share one inside mark, which a high irregular neighbor must see, exactly as above. Even without classifying the link, deg_F(x)≤1+κ≤6, and L≤1+deg_F(x)≤7 (at d=8 the bound is 6). Thus E+(d−2)L/2≤21 at d=8 or 27.5 at d=9, still too small. This rules out every irregular link and proves the claim.
