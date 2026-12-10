# A density threshold replaces full direction coverage in odd-prime Lovász lifts

Let a strongly connected binary cyclic-layer digraph have deck \(P\times Q\), where \(P\) is a finite \(p\)-group, \(Q=\mathbb F_q^d\), \(q\ne p\) is odd prime, and \(d\ge2\). Write \(D\subseteq\mathbf P(Q)\) for the distinct projective directions of its nonzero quotient switch differences. As in the [Frattini lift criterion](https://github.com/eliottcassidy2000/math/commit/8e0146db14dc7f0dc0c616844c798a73867c3f46), suppose the hidden switch span \(E\le P/\Phi(P)\) has codimension at most one. Put \(T_j=(q^j-1)/(q-1)\).

**Theorem.** A forward Hamilton cycle exists if \(|D|\ge4\) and either of the following holds:
\[
 p\nmid q-1
 \qquad\text{or}\qquad
 |D|>1+\frac{2qT_{d-1}}{q+1}.
\]
In particular, the density needed in the bad congruence case is of order \(2/q\), not full projective coverage. In rank two, any four distinct projective directions suffice for every \(p\ne q\). The theorem extends the preceding [full-panel odd-prime result](https://github.com/eliottcassidy2000/math/commit/2332ec18527aa0bc02a74b8614a388a01182dd2a), not the unrestricted [Lovász Hamilton path conjecture](https://conjectures.io/problems/fulloldproblemscatalog-lovaszhamiltonpath-conjecture).

## 1. Connectivity from the holes on two-secants

For a subset \(S\) of \(\operatorname{PG}(j-1,q)\), make a graph by joining two points if their projective line contains at least three points of \(S\). If this graph has \(m\ge2\) connected components, then
\[
 |S|\le \frac{T_j}{\,q-(q-1)/m\,}.
\]
In particular it is connected when \(|S|>2T_j/(q+1)\).

Indeed split the components into two nonempty unions \(A,B\). Every cross pair \((u,v)\in A\times B\) determines a two-secant, distinct from those of other cross pairs, with \(q-1\) missing points. At a missing point \(z\), the two-secants through \(z\) use pairwise disjoint endpoints in both \(A\) and \(B\): once an endpoint and \(z\) are given the line is fixed. There are at most \(\min(|A|,|B|)\) of them. Counting pairs consisting of a cross secant and one of its holes gives
\[
 (q-1)|A||B|\le (T_j-|S|)\min(|A|,|B|).
\]
Take \(A\) a smallest component and use \(|B|\ge(1-1/m)|S|\). This counts a missing point with its allowed incidence multiplicity rather than treating all secants as disjoint.

The scale is close for this geometric step. In affine coordinates, the two slices \([1:0:y]\) and \([1:1:y]\), \(y\in\mathbb F_q^{j-2}\), give a disconnected set of size \(2q^{j-2}\). A line inside a slice has all its \(q\) affine points in that slice, but a line across them has exactly two selected points. This is not a Hamilton-cycle counterexample; it shows where a rich-line connectivity argument stops. In \(\operatorname{PG}(2,3)\) exhaustive enumeration indeed finds maximum disconnected size six.

## 2. Turn a direction-graph edge into a drift change

If \(E\) already fills \(P/\Phi(P)\), any quotient Hamilton cycle lifts. Otherwise normalize the remaining scalar to \(\mathbb F_p\). Denote a band's mark by \(a_i\), quotient difference by \(u_i\in Q\), baseline scalar return by \(w\), and baseline quotient return by \(c\). The relevant directions for tree switching are the images in \(G=Q/\langle c\rangle\), which span \(G\) by strong connectivity. If two bands in one projected direction have different marks, changing just the band label of one selected line gives quotient Hamilton cycles whose drifts differ by \(q(a_i-a_j)\ne0\). So assume each direction has one well-defined mark.

For two differently marked directions \(u,v\):
* If their projective line contains a third available direction, keep all \(q\) parallel affine lines in that third direction, and change just the transverse line from \(u\) to \(v\). Their drift difference is \(q(a_u-a_v)\).
* If \(p\nmid q-1\), use the two opposite combs supported on \(u,v\) alone: \(q\) parallels to \(u\) and one to \(v\), versus one to \(u\) and \(q\) to \(v\). The drift difference is \(q(q-1)(a_u-a_v)\).

In either case build the two alternatives in one affine plane coset, keep all other internal plane trees fixed, and keep the same quotient joins. This is possible even for a sparse spanning panel: the projected available directions generate the quotient by the plane, so the basis-tree construction supplies joins outside the plane. The incidence tree yields forward quotient Hamilton cycles. The one-dimensional Frattini test lifts any of the cycles with nonzero drift to the original deck.

Under the size bound, the rich-line graph of active directions is connected after **every** rebase. For \(c=0\), apply §1 directly in \(Q\). For \(c\ne0\), the fibers of the projective projection away from \([c]\) have exactly \(q\) points apart from \([c]\) itself. Thus the image has at least \((|D|-1)/q>2T_{d-1}/(q+1)\) points. This also covers a rank-one image, where multiple band marks at the only point are handled directly. Therefore whenever the active marks disagree, a rich-line edge with unequal marks exists, or the two marks share one direction. If \(p\nmid q-1\) no density argument is needed.

## 3. Make the marks disagree, or flip the unique drift

The earlier rebase argument only needs four available projective directions once §2 is in place. Exchanging the bases and alternatives on bands indexed by \(I\) changes \(c,w\) by \(\sum_{i\in I}u_i,\sum_{i\in I}a_i\), and negates the selected marks without changing their projective directions.

If all marks vanish, strong connectivity forces \(w\ne0\), giving a nonzero scalar drift \(|Q|w\). If active marks are all zero but a visible mark is nonzero, it is on \([c]\) with \(c\ne0\); rebasing one active zero-mark band makes that old direction active alongside a zero mark. If active marks already differ, apply §2.

It remains that all active marks equal \(a\ne0\). For odd \(p\), if \(c=0\), rebase two independent directions \(u,v\). Then an inverted mark on \(u\) and an unchanged mark outside \([u],[v],[u+v]\) remain active. If \(c\ne0\), rebase one active \(u\). Use an unchanged mark outside \([c],[u],[c+u]\) with the inverted mark on \(u\). The fourth projective direction guarantees the required unchanged band. Thus opposite nonzero marks are active and §2 applies.

For \(p=2\) a common nonzero active mark is 1. If active marks disagree after the rebase, use §2. Otherwise the drift of any minimum tree is \(w+r\bmod2\), where \(r=\dim(Q/\langle c\rangle)\), since \(1+q+\cdots+q^{r-1}\equiv r\bmod2\). Rebase one band outside \(\langle c\rangle\) when \(c\ne0\): \(w\) flips and \(r\) does not. When \(c=0\), rebase two independent bands: \(w\) stays fixed and \(r\) drops by one. Either way the drift flips. A quotient tree with nonzero drift therefore exists.

## Replay and archive transfers

In \(\operatorname{PG}(2,3)\), enumerating all \(2^{13}\) subsets gives 78, 234, 702, 585, and 78 disconnected rich-line graphs at sizes 2 through 6, respectively, and none larger. Define the graph by testing rank two of each selected triple and use ordinary component search.

For a sparse lift replay, take \(P=\mathbb Z_2,\ Q=\mathbb F_5^2\). Use four zero base bands and quotient directions \(e_1,e_2,e_1+e_2,e_1-e_2\), all marked 1 on \(P\). Rebase the first two bands. In original choices, use the first alternative iff the second quotient coordinate is nonzero, the second alternative always, and the other two bases always. Each four-step lap increments the second coordinate, and over five laps the first coordinate increments by \(-1\). Thus the quotient cycle has 25 vertices in its return orbit. Its full loop toggles the scalar five times; the lift visits all 200 vertices and closes. This uses four out of six directions and is outside the earlier full-panel criterion.

Three old-session transfers:
* [March's tournament hypercube projections](https://github.com/eliottcassidy2000/math/commit/2c2e4917d0f26d05404960fe766560bafb23385f) suggest measuring what survives a quotient rather than counting the original directions alone; here the projective fibers have exactly \(q\) available slots.
* [July's Freiman descent-burden split](https://github.com/eliottcassidy2000/math/commit/f6cfa340471fbeb2246091db4de21f6e9edd1991) replaces a uniform-shape demand by the exact threshold at which the alternative geometry can occur. Here count two-secants and the smallest component rather than demanding every line be rich.
* [October's seven-point sphere and Fano incidence audit](https://github.com/eliottcassidy2000/math/commit/04f449d74770f8cece0b27fa206a658ab9b53b96) keeps forced and optional incidences separate. The analogous guardrail here is that a two-secant contributes holes, and a third selected point instead permits a literal switch exchange; neither is inferred from a picture of a nearly full panel.
