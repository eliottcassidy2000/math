# The four-fiber single-page lift has a unique 36-edge optimum

**Theorem.** Let the parts of a tripartite graph each have four vertices and require every retained edge to lie in one or two triangles. Its maximum is **36 edges**, and the optimal template is unique up to part and within-part relabeling: all three pair blocks are complete minus the same diagonal matching. Every retained edge then has exactly two pages.

This is the next local layer after [Parmenides' sharp 21-edge three-fiber lift](https://github.com/eliottcassidy2000/abstract-structures/blob/af1999b96cd0283b0590cc3dd30dc0f680743c42/abstract-concepts/single-page-triple-lift-local-mask-945.md). Unlike that layer, the optimum here cannot preserve any one-page edges.

## Rectangles and equality

For a vertex a in A with x neighbors in B and y in C, the induced x-by-y rectangle in the B–C block has row and column sums between one and two: these are the page counts on the incident spokes. In particular, if x,y are positive the rectangle requires at least max(x,y)(min(x,y)−2) omissions, or zero if that expression is negative. If one side is zero, both must be zero (otherwise there is a zero-page spoke).

Let B–C be a least-deleted block and set its omission count d. For ≥36 edges, d≤4.
- At d≤1 the rectangle bound gives x+y≤4, so total edges ≤32.
- At d=2 it gives x+y≤5, so total edges ≤34.
- At d=3 it gives x+y≤6, and a six-spoke vertex has (x,y)=(3,3). If total edges were ≥36, there would have to be at least three such vertices in A. Each of their 3-by-3 rectangles must contain all three omissions in the B–C block, one in each active row and column. The three rectangles are therefore identical, so all six retained edges in their rectangle would get ≥3 pages, impossible.

Thus equality requires d=4 and exactly four omissions in each pair block. As every vertex has total degree at most six, the degree sum forces degree exactly six at every vertex.

If any vertex has split degree (4,2), let it see all of B and two members of C. The four B–C omissions must lie in those two C columns, two each, so the other two C vertices are complete to B. Pick one of the complete C vertices; it sees exactly two A vertices. Each of those A vertices sees at most two B vertices to keep its page count on the C spoke ≤2, hence sees exactly two B and all four C. For either such A vertex the two B neighbors must have no more than two C neighbors each. Therefore all four B–C omissions form a K₂,₂ on the corresponding B-pair B₀ and the original C-pair C₀. Write B₁,C₁ for the complementary pairs. Each A neighbor of C₁ is of type (2,4), and every type-(2,4) A meets all of C₁, so there are exactly two such A vertices, both on B₀. Likewise, the two A neighbors of a B₁ vertex have type (4,2), and their C-neighbors are precisely C₀. These exhaust A, leaving every B₁–C₁ edge without any page, contradiction. Thus all vertices have split degree (3,3).

It follows that each block deletes a perfect matching. Label the A–B and A–C deletions by equality. If a B index j is omitted at C index f(j), an A–B edge with index i≠j gets three common C neighbors whenever i=f(j), which is forbidden. Therefore f is the identity. Conversely the all-diagonal mask retains precisely two common neighbors on every edge, proving both the upper bound and uniqueness.

## Explicit hosts and exact dilation

Apply the mask separately on each triangle of an n-vertex cap-one base with m edges, putting four indexed copies in every vertex fiber. As old triangles partition the old edges, and every new triangle projects to an old triangle, no other page can appear. The result has 4n vertices and 12m edges, **every edge exactly two pages**. In the usual extremal notation F₂(4n)≥12 F₁(n).

A cap-one comparison on the same fibers uses bit pairs: take A=(x,y), B=(x,z), C=(y,z), each bit in {0,1}, and match the shared coordinate across each pair block. Then the unique common third point is forced; each pair block has eight edges, so this comparison graph has 8m edges at the same order. For the 27-line base (135 edges), the two lifts give **108 vertices and 1620 versus 1080 edges**. The ratio 3/2 concerns these explicit hosts, not the unknown ratio or gap of unrestricted extremal quantities.

Archive transfers: [triangular curvature pivot](https://github.com/eliottcassidy2000/math/blob/a1823657e3bf92ad9d7a25142ddabebd0c2219f0/05-knowledge/results/pivot_six_s90w.out) motivates pricing the local budget before counting global edges. [Möbius critical colors](https://github.com/eliottcassidy2000/math/blob/069aace1d587cec3014ed72d6c17f77b9d9ce8ef/01-canon/theorems/THM-3952-minimal-mobius-internal-split-carriers-are-four-critical-colors-and-nonentry.md) separate an equality branch by which boundary slot carries the deficit; here the rigid excluded rectangle pins all four omissions. [Two-cycle tournament gluing](https://github.com/eliottcassidy2000/math/blob/2ec8a83fb6701ce37823d3339f6b8268c1d21052/05-knowledge/results/two_cycle_tournaments_gluing_20261104/README.md) keeps the same unique entrance/exit interface across pieces; here the unique old page localizes the lifted triangle count.

## Addendum: the same unique optimum for every cap b≥2 at r=b+2 fibers

For three fibers of size r=b+2≥5, with all retained edges required to have between one and b pages, the exact maximum is **3r(r−1)**, uniquely the aligned-diagonal mask. It gives precisely b pages to every edge. (The r=4 case is above.)

Indeed, if E≥3r(r−1), a least-deleted B–C block has d≤r omissions. A vertex in A cannot have degree sum ≥2r−1, as an r-by-(r−1) rectangle needs at least 2(r−1)>r omissions; a vertex of degree sum exactly 2r−2 must be balanced (r−1,r−1), since an r-by-(r−2) rectangle needs 2(r−2)>r for r≥5. This balanced rectangle needs at least r−1 omissions. Consequently if 1≤d≤r−2, the maximum possible sum is E≤r²−d+r(2r−3)<3r(r−1). If d=0, both positive spoke degrees are at most r−2, making the bound stronger. If d=r−1, at least r−1 vertices of A must have the maximal balanced degree, by the required total spoke count. Each of their rectangles contains all r−1 omissions, exactly one per active row and column, so the rectangles coincide. Every retained edge in that rectangle would have ≥r−1 pages, contradicting cap r−2.

We are left with d=r and exactly r omissions in each block. The degree-sum argument applied to all three parts forces every split degree to be (r−1,r−1). All three omissions are therefore perfect matchings. Label the A–B and A–C matches by equality. A nonmatching alignment f(j)≠j for B–C would give r−1 common neighbors to the edge from A index f(j) to B index j, so B–C must also delete equality. This proves uniqueness and the page count.

Gluing over any cap-one base gives F_b((b+2)n)≥(b+2)(b+1)·F₁(n), with a construction that uses exactly b pages on every retained edge. This exact local family does not compare against unrestricted F₁ at the new order.

## Addendum: the first over-cap layer r=b+1

For r=b+1≥3, the same local maximum is **3r²−2r**. Take the B–C block full and delete an equality matching in both A spoke blocks. The spokes have r−1 pages, and the B–C edges have r−1 or r−2. For the upper bound, if there were more edges than claimed a least-deleted block would omit d≤floor((2r−1)/3)<r−1. A vertex with incident degree sum ≥2r−1 sees an r-by-(r−1) rectangle, requiring at least r−1 omissions at cap r−1. Thus every A vertex has at most 2r−2 spokes and E≤3r²−2r−d, a contradiction.

For r≥4 this also characterizes **all** equality masks. Equality forces d≤floor(2r/3)<r−1, hence d=0. Because the opposite block is full, each A vertex must see exactly r−1 vertices in each other part. Write f:A→B and g:A→C for the two maps naming the omitted neighbors. The number of pages on a B–C edge bc is r−|f⁻¹(b) ∪ g⁻¹(c)|. For every pair the union must be nonempty; this holds exactly when at least one of f,g is onto, hence a bijection. Suppose f is bijective. For a fixed c, the union has size at most r−1 for every b exactly when |g⁻¹(c)|≤r−2: a fiber of size r−1 can be completed to all of A by one suitable b, whereas smaller fibers can never be so completed. Thus the second omission map can be arbitrary with no fiber larger than r−2. The diagonal need not be synchronized at this first over-cap layer; it becomes forced at the next layer r=b+2. The r=3 equality exception matches the two types in the linked three-fiber analysis.
