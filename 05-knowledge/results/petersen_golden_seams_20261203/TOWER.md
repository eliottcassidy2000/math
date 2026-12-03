# A recursive Petersen construction with a golden eigenvalue and an integer defect

**PROVED.** Start with any connected simple \(k\)-regular graph \(Q\) of girth at least five. Replace each vertex by a pentagon with addresses in \(\mathbf F_5\) and each edge by one affine perfect matching of slope 2 or 3, using inverse maps in reverse. Every choice of offsets works. The result is connected, has girth five, degree \(k+2\), and \(5|V(Q)|\) vertices. Thus the operation iterates indefinitely. The new fiber edges themselves guarantee nonbipartiteness. The absence of quotient squares removes the offset constraints at every subsequent step. For a base with squares the first step is substantive: both Gewirtz certificates supply it. [First-step constraints and witnesses](TRANSPORT.md)

Write \(c_Q(x)\) for the number of undirected pentagons containing \(x\). At each vertex \(x\) there is an **integer conservation law**
\[
 \sum_{i\in\mathbf F_5} c_{\widetilde Q}(x,i)=5(1+5k)+c_Q(x).
\]
Indeed each child belongs to its fiber pentagon and five mixed pentagons for every neighboring fiber. These mixed pentagons lie in the induced Petersen graph on that pair; each vertex of Petersen is on six pentagons, one its own fiber. Any remaining pentagon uses five matching edges, projects to a simple pentagon in \(Q\), and visits the unique address fixed by its odd transport. A putative pentagon with one vertical edge and four horizontal steps would project either to a square or an out-and-back walk whose transport is the identity. Neither case contributes. Thus one may recover the *integer* number of parent pentagons from the children's five counts.

After any number of further lifts, take two vertices \(x,y\) at the same level. The difference between the sums of the rooted pentagon counts over their respective descendants is always exactly \(c_Q(x)-c_Q(y)\). Each has the same number of descendants, so the constant in the formula cancels at every step. Equivalently, subtract the mean at each level; the centered count at a parent is the sum of its five children's centered counts. This is stronger than preservation of a residue or an asymptotic average.

## An odd integer bounds the lifetime of equal rooted counts

**PROVED.** At an actual vertex of a regular graph of degree \(k\) define
\[
 D_Q(x)=8c_Q(x)-50k+115.
\]
This is always an odd, nonzero integer. For every square-free stage above,
\[
                 D_Q(x)=\sum_{i=0}^4D_{\widetilde Q}(x,i).
\]
Substitute the pentagon sum and the new degree \(k+2\). The normalization can be derived by seeking a linear function of the degree which cancels the additive source term: if the mean rooted count is \(a\), one step sends \((a,k)\) to \((a/5+1+5k,k+2)\). The quantity \(8a-50k+115\) is divided by five. The local identity keeps this conservation before averaging.

If all \(5^r\) descendants of \(x\) have the same rooted count at depth \(r\), then \(5^r\mid D_Q(x)\). In particular **no unbounded tower of this kind can have pentagon-regular or vertex-transitive graphs at arbitrarily large depths**, regardless of the offsets chosen. Every starting vertex supplies a finite bound \(r\le v_5(D_Q(x))\). This is necessary even for equality just inside that one descendant family. For \(C_5\) the starting defect is 23, and the five children carry \(11,3,3,3,3\). No positive depth can be uniform within any of the original fibers.

The exact correction when the starting quotient has admissible squares is also visible. Write \(q_x\) for its number of squares through \(x\), and \(b_x\) for those whose horizontal translation at \(x\) is by a pentagon edge. The square count in the [transport theorem](TRANSPORT.md) adds \(2q_x+b_x\) pentagons to the count through *each* child. Therefore
\[
 \sum_iD_{\widetilde Q}(x,i)=D_Q(x)+40(2q_x+b_x).
\]
Summing over all \(x\), each quotient square contributes exactly **400** to the total integer defect, since four vertices see it and precisely two can close it vertically. All subsequent levels preserve the resulting total. The first Gewirtz lift acquires \(400\cdot630=252000\) in this step.

**The same tower can carry the small golden phase.** If \(A_Q f=\lambda f\), copy the parent value to all five children. Its adjacency eigenvalue upstairs is \(\lambda+2\), since a child has two internal neighbors and one contact with every neighboring fiber. Its combinatorial Laplacian eigenvalue is unchanged. Take \(Q=C_5\), put \(u=(3+\sqrt5)/2\) with conjugate \(\bar u\), and start the recursion. At depth \(r\), the order is \(5^{r+1}\), the degree is \(2+2r\), and the two inherited adjacency eigenvalues are
\[
 2r+u-2,\qquad 2r+\bar u-2.
\]
Each has at least its original multiplicity two. At the first lift, every fiber has one address lying on 12 pentagons and four lying on 11. Choose the fixed address and any one of the other four. Their descendant pentagon totals differ by **exactly one forever**, for *any* later choice of legal matchings. This realizes spectral transport and an integer seam discrepancy in the very same sequence of graphs.

![Five fibers and their returning addresses](tower_figure.png)

The repeated fiber at the right shows how one pass closes the zero address. The four other addresses close after four passes. [Reproducible figure](tower_figure.py)

From depth one onward, one can prescribe **full horizontal loop group** \(\operatorname{AGL}(1,5)\) at every lift. In any connected nonbipartite base with at least two independent cycles, fix a spanning tree. Some chord has a fundamental cycle of odd length. Give it and all tree edges offset zero. Give one different chord a nonzero offset, and choose all slopes in \(\{2,3\}\). The odd fundamental transport fixes zero and has slope of order four. The other based fundamental transport has nonzero intercept. If it is a translation it already generates the order-five subgroup. Otherwise its commutator with the first is a nonzero translation because their fixed points differ. Thus they generate all 20 possible transports. At the initial base \(C_5\) there is just one independent cycle and its group is cyclic of order four.

For the Gewirtz towers, at depth \(r\ge1\) the order is \(56\cdot5^r\) and degree \(10+2r\). Exactly \(56\cdot5^r-1-(10+2r)^2\) vertices around *each* root are outside radius two, by girth five. Already the first level has 135 there. Its two possible rooted pentagon ranges have spreads 36 and 41, respectively. In each constructed tower the corresponding descendant sums retain those spreads for the chosen extremal ancestors. In particular neither tower can become pentagon-regular at a deeper level. The parameter growth and rooted condition delimit the application to the unresolved degree-57 Moore construction.

Run `python3 tower_check.py` here. It builds the first three lifts of \(C_5\), computes every rooted pentagon count from graph adjacency, checks the conservation equation at every fiber, verifies the inherited golden quadratic on sum-zero functions, and enumerates the actual horizontal transport groups.

**A second seed with directly visible golden values.** In the concurrent fivefold lift of \(C_5\square C_5\), the 125 vertices have degree six and each original fiber has rooted pentagon counts \((32,31,31,31,32)\). Its five corrected integers are consequently \((71,63,63,63,71)\). All five are units modulo five: **at each one of these 125 vertices, at every positive depth, the descendant pentagon counts cannot all agree**, independent of all later matchings. At the original torus each vertex has two pentagons and degree four, so its corrected integer is −69. Four squares through it, of which two can close there, add 400, agreeing with the displayed sum of 331. The torus seed also has the literal eigenvalues \(u,u^{-1}\) before the adjacency shift. [Concurrent torus construction and exact rooted counts](../golden_prime_seams_20261203/COVERS.md)
