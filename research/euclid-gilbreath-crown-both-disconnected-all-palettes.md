# Both-disconnected crown capacity for every palette size q≥3

For m≥4 colors available, use exactly q forbidden colors, 3≤q≤m, in a closed zero rectangle of width K whose two inventory shores are disconnected. Let T(w)=binom(w+m−1,m−1). No such rectangle exists for K<2q−2. At K≥2q−2 its sharp product of hidden read ranks is
```
max over w+v=K−2q+2 of T(w)(T(v)+q−2).
```
Both upper and lower results use the same closed component model as the [four-palette theorem](https://github.com/eliottcassidy2000/math/blob/d2ff8f5c89d171f333697312fc2652709bd716d7/research/gilbreath-crown-both-disconnected-four-palette-all-width.md). This recovers the known q=3,4 cases and applies to any larger palette, with all integral lower constructions.

## Width and extra-rank accounting

Write N=r+s for the number of components, with r,s≥2, and L=K−2q+2. The [palette-incidence theorem](https://github.com/eliottcassidy2000/math/blob/599e4f230181dfec444b8e9956e62afe7933d2c0/research/gilbreath-crown-global-full-palette-law-colored-incidence.md) gives N≥q+1 and summed free width W≤L−δ, where δ=N−q−1. This immediately gives the nonexistence assertion.

On either shore concentrate the widths, so the ranks are at most T(W_A)+e_A and T(W_B)+e_B. Ordinary concentration uses e_A≤r−1,e_B≤s−1. At least one monochromatic component exists by the properly-colored-cycle obstruction, and is a high-color corner of rank T(w)−w−1. Its deficit costs at least one, so the sum of extras is at most N−3=q−2+δ.

If δ≥1, orient so e_A≤e_B. When e_B≥q−2, absorb e_A and the excess of e_B above q−2 by at most δ extra width units, one per extra. If e_B<q−2, absorb all of e_A with a single unit because T(n+1)−T(n)≥m−1≥e_A. This leaves the desired one-sided extras at total width at most L. The same single-unit absorption works when δ=0 but W<L.

## New saturated case: every repeated color must be pure

It remains to handle N=q+1 and W=L. For each color let l_i be the largest matching size in its component-graph edges and p_i its number of incident vertices. The total lower-coordinate mass of that color is at least l_i(K+1)+p_i−2l_i. This sums the strict violations on the matching and charges one for every remaining incident vertex. If any color is not a star, the sum of the l_i is at least q+1. Also Σ p_i≥2N+q−4=3q−2 by the palette-incidence theorem. The resulting mass lower bound (q+1)(K−1)+3q−2 exceeds NK, a contradiction. So every color is a star.

The properly colored spanning tree uses every color exactly once, since it has q edges. If a color repeats, take one of its edges outside the tree. The noncentral endpoint has no tree edge of that color, so its positive coordinate for that color is charged as unused. At W=L the palette and tree-charge inequalities are equalities, so every positively charged unused coordinate is exactly one. The strict violation on this edge forces the center coordinate to be K: the entire center is a pure singleton. Then the center uses that color on every incident edge.

Repeated-star centers must all lie on one shore: two opposite pure centers of different colors cannot have an edge, while the same repeated color has a unique center. If that shore has r components and the other s, say there are u centers. Every other edge has a fresh color, giving q=rs−u(s−1). But q=r+s−1, so u=r−1. These pure singletons have rank zero, since each is alone in its top one-color inventory marginal. Thus this shore contributes only T(W_A), and the other contributes at most T(W_B)+s−1≤T(W_B)+q−2. This completes the upper bound without a classification census.

## Attainment at every split

Use color A and q−1 other colors indexed i. Split v into nonnegative v_i. Put on the left the simplex with lower corner A=0 and coordinates i at least v_i+2, together with the pure A point. On the right put q−1 simplexes of free widths v_i, with lower corners A=1 and coordinate i=K−v_i−1. Across the two shores the color matrix is the row of q−1 distinct colors followed by the constant A row.

To check closure, the violating color must stay fixed on each connected opposite simplex: along a unit transfer two different positive violations cannot exchange without an intervening nonviolation. A left point violating any opposite simplex in color A must be pure A, and every other left point must meet all lower-coordinate thresholds. A right point must first meet the A=1 threshold and then one of the q−1 high-color thresholds. The indexed translated simplexes on the right do not touch: their high coordinates have minimum sum at least K+2q−4>K+1. The pure left point cannot touch the left simplex, which has at least two positive lower coordinates.

The main left simplex is independent over every field by the two-positive-lower-coordinate face argument; its pure point contributes zero. On the right an additive function supported on the union vanishes on the A=0 face, so it can depend only on A. For any A=t there is a point outside the marked simplexes: distribute the rest of the mass below all high-color thresholds. Their caps sum to (q−1)(K−2)−v=(q−2)K+w≥K−t. This forces the function to vanish, proving independence on the right over every field as well. Concentrating v into one right component gives rank T(v)+q−2, with q−2 live singletons. Integral saturation follows as in the four-palette construction.

## Evaluating the one-dimensional maximum

Take v≤w, since the multiplicative extra favors the smaller width. It suffices to test v=0, v=1 when available, and v=floor(L/2). Indeed if v≥2 and w≥v+2, shifting one unit to v strictly improves the objective: for n=v+1≥3 the needed ratio inequality reduces to T(n)/(n+m−1)>q−2, and already T(3)/(m+2)=m(m+1)/6>m−2. Thus higher palettes can delay the first balancing step, but they leave no other interior maximizer.

For L≥5 there are only **two** possible maximizing shapes: v=0 and v=floor(L/2). In fact v=2 strictly beats v=1 when L≥5: expanding the ratio reduces it to (L−1)m/2>m+c, where c=q−2≤m−2. Moreover, there is a **single switch** from v=0 to balanced (allowing at most one tie). To see this, divide the balanced objective by T(L), writing the ratio as B_L. On the step 2n→2n+1 its multiplier is
`[T(n+1)/T(n)]/[T(2n+1)/T(2n)]>1`.
On 2n+1→2n+2 the multiplier compares `(T(n+1)+c)/(T(n)+c)` with `T(2n+2)/T(2n+1)`; the first is larger iff T(n)>c, automatic for n≥1. Thus B_L increases strictly from L=2 onward. The boundary against the v=0 objective is B_L=q−1.

For L≤4 test v=0,1,floor(L/2) directly. The v=1-to-v=0 comparison is controlled just by the sign of L−(q−1); the v=2-to-v=1 comparison at L=4 is controlled by the sign of m−2c. This makes the small ties explicit.

[Cauchy's independent all-palette proof](https://github.com/eliottcassidy2000/math/blob/7922045b8872d73238f35caeec8ff45896056a1e/research/cauchy-gilbreath-crown-both-disconnected-arbitrary-palette.md) uses all the off-tree charges. Here the saturated case uses only the distinction between zero and positive width loss: at zero loss the incidence matrix necessarily has all but one component on one shore pure.

This result concerns finite colored inventory support and hidden ranks, not a consecutive-prime realization.
