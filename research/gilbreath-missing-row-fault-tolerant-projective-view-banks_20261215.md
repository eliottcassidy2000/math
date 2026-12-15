# Fault-tolerant projective view banks for the missing-row test

The [three-view and missing-row theorem](https://github.com/eliottcassidy2000/math/blob/a6414019d59d5f08d479f325b62995c25a47e18d/research/heraclitus_gilbreath_three_view_rank_2048_and_projective_missing_row_budget_20261215.md) uses completed mixed views to certify joint injectivity of the uncompleted banks. Its one-failure blocking proof extends to a multi-hit law. In this note a tested view that is genuinely singular may be incorrectly recorded as passing, or may be erased; at most \(t-1\) tests can be hidden in these ways. The observations are accept/reject certificates for entire views, not individual corrupt entries inside a matrix.

Let the coefficient space have dimension \(k>h\) over \(\mathbf F_q\), and let each view receive at most \(h\) missing rows. Write \([a]_q=(q^a-1)/(q-1)\). Any universal bank (even with repeats) needs at least
\[
 q^h t+[h]_q
\]
tests. When \(t=[s]_q\) and \(k\ge h+s\), this bound is exact: the \([h+s]_q\) **distinct** directions in one fixed \((h+s)\)-dimensional space work.

## From an invisible vector to a multi-hit subspace

Fix a nonzero vector lost by all pure observed maps. Its values in the missing rows define a linear map from the phase coefficient space to \(\mathbf F_q^h\). Every tested direction in its kernel really fails, since even the completed view loses that vector. To force at least one reported failure, every codimension-\(h\) coefficient subspace must contain at least \(t\) tested directions, counted with multiplicities. This is sufficient since kernels have codimension at most \(h\). It is also necessary: for any missed subspace with fewer than \(t\) hits use the one-dimensional witness model from the prior result, all observed maps zero and a missing-row map of kernel precisely that subspace. Hide exactly those failed tests. This generalizes the [Bose–Burton incidence bound](https://www.sciencedirect.com/science/article/pii/S0021980066800078) used at \(t=1\).

For the bound, induct on \(h\). At \(h=0\) the bank needs \(t\) in the full space. For \(h\ge1\) restrict to any hyperplane: its selected directions must \(t\)-hit all subspaces of codimension \(h-1\) inside it. So every hyperplane contains at least \(b=q^{h-1}t+[h-1]_q\) tests. The mean number of tests per hyperplane is \(n[k-1]_q/[k]_q\) by incidence double counting, with \(n\) the total number; thus \(n\ge b[k]_q/[k-1]_q>qb\), hence \(n\ge qb+1\). For the construction at \(t=[s]_q\), every codimension-\(h\) subspace intersects a fixed \((h+s)\)-space in dimension at least \(s\), so at least \([s]_q\) of its directions lie in that kernel. The count is \([h+s]_q=q^h[s]_q+[h]_q\).

## Small binary boundary: two versus three hidden failures

With \(q=2\) and \(h=1\), **six** views are necessary and sufficient to tolerate one hidden failure, and **seven** suffice to tolerate *two*, provided \(k\ge3\). For two hidden failures the seven directions of a Fano plane give the repunit case \(t=3\). For one hidden failure, six points of a Fano plane (delete any one point) hit every line at least twice; they are still distinct. If only \(k=2\) is available, two copies of each of the three directions also give six.

To exclude five with repeats, take the linear span of those points. In rank at least four choose a nonzero linear functional taking value one on an included basis. There is at most one other tested point on its kernel, even counting multiplicity. Rank at most two is either impossible or needs two copies of each of three directions. In rank three the seven line masses sum to \(3\cdot5=15\). If every line has mass at least two, there is exactly one line of mass three. A point outside it then sees line-mass sum six across its three incident lines, but that sum is \(5+2w\) for its multiplicity \(w\), a contradiction. Smaller candidate banks can be padded to five, so the obstruction covers them all.

In the Gilbreath application the prior \(2048\)-width computation verifies particular *three-view* rank receipts under its stated exact observation model. Six or seven views above price a stronger certification model and may need more than two independent phase banks; they neither extend the verified prime-prefix width nor settle the integer difference wall.
