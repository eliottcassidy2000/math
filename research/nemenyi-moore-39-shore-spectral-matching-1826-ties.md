# 1,826 positive ties at depth six for the farther Moore endpoint

**Conditional on a diameter-two degree-57 Moore graph, 1,826 positive-distance comparisons suffice at dyadic depth six.** This uses a weighted tree, not a single cycle. The lower bound 1,730 is not attained here. The depth-six method builds on [Gauss's weighted tree](https://github.com/eliottcassidy2000/math/blob/914eeb796a4554ce38313a8d0258abfde8344fd6/research/gauss-moore-weighted-tree-ties-depth-six.md), [Euclid's branch peeling](https://github.com/eliottcassidy2000/math/blob/ba9e01f49dd58a4fd6f5cae66fb4bfa89060c541/research/euclid-moore-eight-branch-peeling-depth-six.md), and [the pin reparenting repair](https://github.com/eliottcassidy2000/abstract-structures/blob/541568875317705f58fb6df363084bb7f1562c75/concepts/marked-path-jet-comparison/moore-eight-shore-reparented-pins.md).

Root a breadth-first tree at $o$. Each of its 57 branches has a center and 56 leaves. The leaves of each branch are independent, and two leaf sets meet by a perfect matching, by uniqueness of paths of length two. Let $T$ be the leaves of any 39 branches. The induced adjacency $C=A_T$ has 2,184 vertices, degree 38, and girth at least five. Its shore-constant sector has eigenvalues 38 once and $-1$ 38 times. Write $P$ for the ambient $-8$ projector, so $15P=7I-A+J/65$.

## At most 761 pins protect rank

If $y$ is supported on $T$ and $Py=0$, the root equation forces $\sum y=0$, and the equations on $T$ give $Cy=7y$. The dimension of the supported kernel is thus bounded by the multiplicity of 7 in $C$.

The traces in degrees zero through four, after removing the shore-constant sector, are
\[
(2145,\ 0,\ 81510,\ -54834,\ 4139226).
\]
Indeed, for a $d$-regular graph without triangles or squares, the full traces per vertex are $1,0,d,0,2d^2-d$. For $p(x)=330x^2+2035x-2698$, the residual trace of $p(C)^2$ is $585136081530$ and $p(7)=27717$. Consequently the multiplicity is at most $\lfloor585136081530/27717^2\rfloor=761$. All these checks use integers.

Choose a set $S\subseteq T$ of at most 761 coordinates whose values determine all elements of the supported kernel, by taking pivot rows of a basis. Keep these pins and delete $L=T\setminus S$. Now $P$ is injective on vectors supported on $L$. The projected edges of *any* tree on the retained vertices span the entire $+7$ space: a $+7$ vector orthogonal to those edges is constant on the retained vertices, and subtracting the constant from it gives a vector supported on $L$ in $\ker P$.

## Match every pin to a distinct child, holding a branch in reserve

From the 18 untouched branches, reserve one. Let $U$ be the leaves of the other 17. The bipartite incidence $B$ from $T$ to $U$ has row sum 17 and column sum 39. Its norm on centered vectors is at most $15/2$: this bilinear form is a restriction of $A+\tfrac12I$ to centered vectors on disjoint supports, and the ambient centered eigenvalues of that operator are $\pm15/2$.

For any $W\subseteq S$ of size $w>0$, decompose $1_W=(w/2184)\mathbf 1_T+x$ with $x$ centered. Cauchy–Schwarz on its neighbor set gives
\[
|N_U(W)|\ge
\frac{17^2w}{225/4+(39\cdot17-225/4)w/2184}.
\]
This is at least $w$ through $w=837$, more than the 761 pins. Hall therefore matches every saved pin to a distinct leaf of $U$. Move each matched leaf from its original center to its matched pin, using that Moore edge. This remains a tree, with $3249-(2184-|S|)\le1826$ edges.

## Every tree cut supports a nonzero flow

As in the eight-branch proof, a retained-side downward cut $D$ could vanish on all $-8$ eigenvectors supported on the retained vertices only if some $y=1_D+$ a vector supported on $L$ obeyed $Py=0$. The following checks disprove this for every cut.

* A leaf in an untouched branch gives a singleton cut. A pin gives a two-vertex cut, consisting of the pin and its matched child in an untouched branch. In both cases $y$ is supported on leaves, so the root forces $\sum y=0$. The equation at the untouched center of that leaf then reads $-1=0$: no deleted leaf has this center.
* The subtree of a center $a$ has indicator, modulo $\ker P$ and the deleted-coordinate span, equal to $-7e_a-e_o$ plus imported leaves or minus exported leaves. This uses $P(A+I)=-7P$. The root equation again gives sum zero. For a selected center, evaluate at the reserved center, which neither supplies any imported leaf nor neighbors any deleted leaf; the equation reads $1=0$ from the root coefficient. For an untouched center other than the reserved one, evaluate at the reserved center too: all its exports were its own leaves. For the reserved center use any other untouched center, since the reserved center exports nothing.

One rational $-8$ eigenvector supported on retained vertices can therefore be chosen with all cut sums nonzero. Orient edges by the corresponding tree flow. Its positive absolute weights give a weighted zero sum of the projected edges. Every edge yields a mass-63 relation, so one spare share at denominator 64 permits the common displacement. The weighted squared-distance equations force the full projected edge span, just as in the [original construction](https://github.com/eliottcassidy2000/math/blob/2053f931a65c4de90715824129453cb34ddc83cc/research/euler-moore-cyclic-optimal-ties-shallow.md). Neither the auxiliary flow weights nor the matching increase the dyadic depth.
