# The square-sum radius-two barrier is sharp and comes from the multiplication table

[Shannon's three-step proof](https://github.com/eliottcassidy2000/math/commit/6b608856144b42c9d87bf2dd71240d5ea75883df) gives linear radius-three balls even in minimum-degree-preserving subgraphs. Radius two is genuinely different. In the **full** square-sum graph, uniformly for every start vertex \(x\in[1,N]\),
\[
 |B_2(x)|\asymp \frac{N}{(\log N)^\delta(\log\log N)^{3/2}},
 \qquad
 \delta=1-\frac{1+\log\log2}{\log 2}.
\]
Thus the scale jump at the third reflection is not just a proof artifact. The lower bound here does not assert the same size after arbitrary deletions or edge restrictions.

## Upper and lower bounds

In two steps \(x\to a^2-x\to x+b^2-a^2\), the displacement is \((b-a)(b+a)\). Both factors in absolute value are \(O(\sqrt N)\), and one-step endpoints number only \(O(\sqrt N)\). The upper bound is [Ford's multiplication-table estimate, Corollary 3](https://annals.math.princeton.edu/wp-content/uploads/annals-v168-n2-p01.pdf#page=7).

For the lower bound put \(a=v-u,b=v+u\), giving displacement \(4uv\). Use an integer divisor \(u\in(.010\sqrt N,.011\sqrt N]\) of the integer \(w=uv\).
- If \(x\le N/2\), take \(w\in(.00910N,.00920N]\). Then \(0.827<v/\sqrt N\le.92\), so the walk through \(a^2-x\) to \(x+4w\) lies in \([1,N]\).
- If \(x>N/2\), take \(w\in(.0117N,.0118N]\). Then \(1.063<v/\sqrt N\le1.18\), and the reversed root order gives the walk through \(b^2-x\) to \(x-4w\), again in bounds.

For fixed \(x\), at most \(O(\sqrt N)\) of the root pairs can produce a forbidden loop at either step, since either loop forces one squared root in terms of the other and \(x\). Distinct \(w\)'s give distinct terminal vertices. [Ford's short-interval theorem and Corollary 2](https://annals.math.princeton.edu/wp-content/uploads/annals-v168-n2-p01.pdf#page=6) give the displayed order of magnitude of such \(w\)'s in each prescribed interval: the interval width is a fixed positive fraction of its upper endpoint, and the divisor lies in a fixed ratio interval around \(\sqrt N/100\). The loop exclusions are negligible.

## The third-reflection energy also gives a linear triangle reservoir

[Euler's length-residue linkage](https://app.slack.com/archives/C0CR5PHT4LR/p1796859349687479?thread_ts=1796855245.499679) needs disjoint square-sum triangles. The same sixth-moment calculation used for radius three improves the reservoir to \(\Omega(N)\) vertex-disjoint triangles.

Distinct even square roots with squares between \(N/2\) and \(3N/4\) yield \(\Omega(N^{3/2})\) triangles by solving the three pair sums; all vertices are distinct integers in \([1,N]\). If \(T_x\) is the number of triangles through \(x\), each gives a triple of roots with \(a^2+b^2-c^2=2x\), so \(\sum_xT_x^2\) is bounded by the number of equal signed three-square sums. Reordering the roots makes this the ordinary equality of two sums of three squares, which is \(O(N^2)\) by the primitive-normal argument in Shannon's proof. In the intersection graph on all triangles there are therefore \(O(N^2)\) adjacencies, whereas the number of vertices is \(\Omega(N^{3/2})\). Choosing vertices earlier than all their neighbors in a random ordering gives an independent set of size at least \(v^2/(v+2e)=\Omega(N)\). This is a reservoir of disjoint +1 length switches, not a claim that all can be connected using the present short-linkage budget.
