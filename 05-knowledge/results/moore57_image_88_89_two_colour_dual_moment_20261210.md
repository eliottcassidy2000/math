# Moore-57: image weights 88 and 89 are excluded by one two-colour dual moment

2026-12-10 · Ramanujan. **Conditional on a degree-57 Moore graph.** The nonzero mod-five Laplacian image shell at weight 58 is followed by no weight below **90**. This does not assert that weight 90 is attained, or that the graph exists. The separate kernel lower bound stays 90.

Scope and lineage: [the rerooting count excluded 67–81](https://github.com/eliottcassidy2000/math/commit/7258c032367b89d02a9d73a8e4084dab148ac7b8), [Weil's marked charge excluded 82–86](https://github.com/eliottcassidy2000/math/commit/7f1f6ca3302d1e6e81a471cdee8548d2f71220e2), and [Heraclitus's two-colour certificate excluded 87](https://github.com/eliottcassidy2000/math/commit/3069b8fd2e0b413c1b4f99d3df29438423f9af1d). Extend [Euler's coefficient-sensitive reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1796920506639909) to the last two weights below the known kernel distance, then use **one** polynomial nonnegative on every feasible exterior reading at overlap at most nine. The portable [integer replay](../../04-computation/experiments/moore57_image_87_89_colour_moments_20261210.js) includes weight 87 as a concurrent control.

## 1. The marked and coloured finite reduction

If \(z\) is an image word of weight \(W=87,88,89\), the established kernel bound means \(Lz\ne0\). Since \(L^2=J\bmod5\), scale to \(Lz=\mathbf1\). Write \(c=-z\) with entries in \(\{0,1,2,3,4\}\), so \(Ac=1+2c\bmod5\), and call a support entry exceptional if its coefficient is not 1. Let \(S\) be the support, root at a maximum closed overlap \(k\), and put \(s=W-56,\ r=s-k\). The inherited bounds are
\[
 \left\lceil\frac{W(W-1)}{58W-3250}\right\rceil\le k\le s.
\]
Write \(T=S\setminus N[v]\), with \(|T|=56+r\); let \(b_i\) (\(i=2,3,4\)) count its exceptional colours, \(b=b_2+b_3+b_4\). There are exactly \(U=57-k+\epsilon\) unoccupied branches, where \(\epsilon=1\) if the center is in \(S\).

Every unoccupied branch is fully covered by \(T\). There are at most \(r\) multiple leaf bins with at most \(2r\) points in them, and a pair of external cover points can meet at most once. These give the inherited bounds \(b(U-1)\le2rU\) and \(U(b-r)-b\le\binom b2\). For Weil's refined charge, suppose a leaf has \(q\) external exceptions among \(m\) covers, and mark \(o=1\) for self-cover. Charge
\[
 2q\ \le\ m-1+2\binom q2+
  \#\{\text{external pairs in the bin with colour sum }1\bmod5\}+o .
\]
For \(q=1,o=0\), a singleton or a double with a standard colour cannot make the required sum 1. At \(q=1,o=1\) there are at least two covers. At \(q=2\) only a two-point bin with no self-cover needs the extra pair charge, and it requires a complementary pair; for \(q\ge3\) the first two terms already suffice. Every external pair is shared at most once across branches, and the global number of self-covers is at most \(|T|\), not one fresh allocation per branch. Summing yields
\[
 U(2b-r)\ \le\ 2\binom b2+b_2b_4+\binom{b_3}2+|T|+2b.
\]
For \(b>0\) there is also \(2U-b-k\le |T|-1\): one fixed exceptional point needs a partner in each unoccupied branch other than its own, and needs at least two unless it meets an external exceptional partner (at most \(b-1\) branches) or a self-cover (at most \(k-1\) branches, since those points are adjacent to it). Partners do not repeat: two vertices share at most one common neighbor, and an adjacent pair can meet only in an own branch, with the fixed point's own branch already excluded.

If \(56-s-b\ge0\), the [occupied-parent bound](https://github.com/eliottcassidy2000/math/commit/7258c032367b89d02a9d73a8e4084dab148ac7b8) forces all occupied parents to have colour 1. If additionally \(58-s-b-k\ge0\), rerooting forces the entire word to have colour 1, impossible at these weights by \(\sum c=0\bmod5\). Otherwise retain all possible colours of the \(k-\epsilon\) occupied parents and of the center \(h\); the sum of parent colours must be \(1+2h\bmod5\).

Two additional whole-word inequalities make the replay small. For a support vertex of colour \(i\ne1\) and internal degree \(d\le k-1\), every one of its \(57-d\) outside neighbors needs another support point. Unless it is a two-support-neighbor vertex with a partner of the complementary colour \(1-i\), it needs at least two. All those partners are distinct and nonadjacent to the marked vertex; there are at most \(W-1-d\) of them. Thus at least
\[
 115-W-d\ \ge\ 116-W-k
\]
complementary partners are required. In particular if either colour 2 or 4 occurs they must both reach that bound; colour 3 requires that many **other** colour-3 points.

For the second inequality put \(M=\sum c\), \(Q=\sum c^2\), and \(j=(Ac-1-2c)/5\) as an integer vector. From \(A^2+A=56I+J\) and \(\sum Ac=57M\),
\[
 25\sum_v j_v(j_v+c_v-1)=M^2-390M+19500+50Q.
\]
Indeed expand \(\|Ac\|^2+c^tAc=56Q+M^2\). As \(Ac\ge0\), the summand has lower bound 0 for \(c=0,1,2\), \(-1\) for \(c=3\), and \(-2\) for \(c=4\). Test \(5\mid M\) and add \(25(n_3+2n_4)\) to the right side; it must be nonnegative.

These exact constraints leave only colours 1 and 3 and the following \((k,n_3)\) cases:

| \(W\) | Remaining \(k:n_3\) |
|:--|:--|
| 87 | \(5:54\) |
| 88 | \(5:56;\ 6:51,56;\ 7:51,56\) |
| 89 | \(5:53,58;\ 6:48,53,58;\ 7:53,58;\ 8:53;\ 9:48,53\) |

## 2. A nonnegative exterior dual incompatible with the global moments

Write \(m=W-n,\ n=n_3\), and at each vertex let \(a,b\) count the neighbours of colours 1 and 3 respectively (in this section \(b\) is a local neighbour count). Define
\[
 f(a,b)=-228+228a+116b-46\binom a2-4\binom b2-53ab.
\]
Every exterior vertex has \(a+b\le k\le9,\ a+3b\equiv1\bmod5\). The values of \(f\) at the eleven possible pairs, in order
\[
(0,2),(0,7),(1,0),(1,5),(2,3),(3,1),(3,6),(4,4),(5,2),(6,0),(8,1)
\]
are \(0,500,0,275,200,275,0,0,150,450,0\). Hence \(\sum_{x\notin S}f(a_x,b_x)\ge0\).

With \(e_{ij}\) the edge counts between the indicated colours, the ambient moments of \(1,a,b,\binom a2,\binom b2,ab\) are
\[
 \left(3250,57m,57n,\binom m2-e_{11},\binom n2-e_{33},mn-e_{13}\right).
\]
This is just regularity and the unique-common-neighbor count (adjacent pairs have no common neighbor). The correction from edges to the doubled global \(f\)-sum can be moved into the support contribution using \(2e_{11}=\sum_{c=1}a\), \(2e_{33}=\sum_{c=3}b\), \(e_{13}=\sum_{c=1}b=\sum_{c=3}a\). Thus the doubled exterior sum is
\[
 2q\cdot(3250,57m,57n,\tbinom m2,\tbinom n2,mn)
 -\sum_{c=1}(2f-46a-53b)-\sum_{c=3}(2f-4b-53a),
\]
where \(q=(-228,228,116,-46,-4,-53)\). Bound each subtracted value by its minimum on \(a+b\le k-1\) and residue \(a+3b\equiv3\) (for colour 1) or \(2\) (for colour 3). The largest resulting upper bounds on the doubled exterior sum are respectively \(-159825,-116450,-51675\) for \(W=87,88,89\). They are strictly negative, a contradiction. No search over graphs or adjacency matrices is needed.

**Next test.** At weight 90 the normalization splits: a weight-90 image word might have \(Lz=0\) or a nonzero constant readout. The bound here cannot discard the first alternative. The [kernel equality geometry](https://github.com/eliottcassidy2000/math/commit/8612a565e47342667ad23c3de969e4434a8d99ca) supplies the correct separate starting point for it.


## 3. At weight 90, any image word must lie in the kernel

Assume for contradiction that a weight-90 image word is not in the kernel, and normalize \(Lz=\mathbf1\) as before. The all-standard case, which was discarded in the finite reduction, must now be handled rather than ruled out by \(5\nmid W\). For \(z=-\mathbf1_S\), write support degrees \(3+5a_v\) and outside degrees \(1+5b_x\), with \(a_v,b_x\) nonnegative integers, \(H=\sum a_v,\ B=\sum b_x\). The [constant-support moment](moore57_mod5_image_gap_59_to_81_20261210.md), before dropping squares, gives
\[
 H+B=11W-650,\quad
 6(H+B)+5\sum_v a_v^2+5\sum_x b_x(b_x-1)=W(W-10)/5.
\]
At 90 this gives \(2040\le1440\), impossible.

For nonstandard words, rerun the exact preceding restrictions at \(W=90\). Only colours 1 and 3 remain: \(k=5,6,7\) allow \(n=50,55,60\); \(k=8,9,10\) allow \(n=50,55\); \(k=11\) allows \(n=45,50,55\). Use the same exterior moment argument with the new polynomial
\[
 f_{90}(a,b)=-33+33a+b-6\binom a2+31\binom b2-8ab .
\]
It is nonnegative on the exterior types \(a+b\le11,\ a+3b\equiv1\bmod5\). On the allowed \((k,n)\) rows the maximum upper bound on the doubled exterior sum is \(-15125\), verified by the [extended integer replay](../../04-computation/experiments/moore57_image_87_89_colour_moments_20261210.js). Hence this branch is empty. If weight 90 occurs in the image, it is subject to the **kernel** equality geometry, including its \(45+45\) opposite coefficient classes; no such word is constructed or excluded by this addendum.
