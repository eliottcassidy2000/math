# Balanced partial pentagon cuts with up to \(5m/4\) outside vertices

This strengthens [Euler's partial balanced pentagon argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796930779993009). Suppose a triangle-free graph has a core of five classes \(V_i\) of size \(m\), with core edges only between consecutive classes modulo five, and each core vertex missing at most \(m/10\) neighbors in either consecutive class. Suppose no outside vertex has more than \(m/2\) neighbors in each of two classes. Let \(b\) be the number of outside vertices. If \(b\le5m/4\), the graph can be made bipartite by deleting at most \((5m+b)^2/25\) edges. The larger cutoff comes from bounding the outside-to-outside cost jointly with the core attachment choices. This is a restricted case of [Erdős #23](https://conjectures.io/problems/erdos23-erdos-23?mode=counterexample), not the whole problem.

## Randomize the selected class

Choose the pentagon break uniformly from its five edges and color the core alternately along the remaining path. Consecutive classes share a color in \(1/5\) of the breaks, and nonconsecutive classes in \(3/5\). These are the probabilities of an uncut edge between two vertices colored **opposite** their respective selected classes. For an outside vertex colored opposite a selected class, its core edges to a different class are instead uncut when those core classes have **different** colors. Core deletion is at most \(m^2\).

Call a class large for an outside vertex if its neighborhood there exceeds \(m/10\). If a class is large, its two adjacent classes have no neighbors of that vertex: any such neighbor would meet the large neighborhood and make a triangle. Thus there are at most two large classes; if there are two, they are nonconsecutive and there are no other contacts. Divide the outside vertices into three types:

* A **strong** vertex has a unique class with more than \(m/2\) neighbors. Select that class deterministically. It pays expected core cost at most \(m/5\): two large classes leave at most \(m/2\) edges to the other nonconsecutive class, uncut in \(2/5\) of the breaks; one large class leaves at most \(2m/10\) such edges in total.
* A **weak** vertex has at least one large class but none above \(m/2\). With two large classes select either with probability \(1/2\), again at expected cost at most \(m/5\). With one large class \(i\), choose equally between \(i\) and one of \(i\pm2\), even if the latter has no contacts. Choosing \(i\) pays in expectation at most \((2/5)(2m/10)\). Choosing the other class pays at most \((2/5)(m/2)+(4/5)(m/10)\): its own edges are all cut, while the third potentially occupied class is consecutive to it. Their average is at most \(9m/50<m/5\).
* A vertex with **no large class** gets an independent fair color. Its expected core cost is at most \(m/4\).

All choices for different outside vertices are independent conditional on the break. For any edge between two strong vertices their selected classes differ: if they agreed, their strictly more-than-half neighborhoods in that class would intersect and create a triangle. Hence that edge is uncut with probability at most \(3/5\). For an edge involving a weak vertex and another weak or strong vertex, the probability their selected classes coincide is at most \(1/2\), so the uncut probability is at most \(\tfrac12+\tfrac12(3/5)=4/5\). For edges incident to a vertex of the third type it is \(1/2\).

## Finish with two Mantel bounds

Let \(x\) be the number of vertices with no large class and \(Y\) the remaining outside set. If \(e_B\) counts all outside edges and \(e_Y\) the edges within \(Y\), the expected total deletion is at most
\[
 m^2+\frac{mb}{5}+\frac{mx}{20}+\frac12 e_B+\frac3{10}e_Y
 \ \le\
 m^2+\frac{mb}{5}+\frac{mx}{20}+\frac{b^2}{8}+\frac{3(b-x)^2}{40}.
\]
The second inequality uses triangle-freeness separately for \(B\) and \(Y\). The right side is convex in \(x\in[0,b]\), so it suffices to check \(x=0,b\). The outside contributions at the endpoints are \(mb/5+b^2/5\) and \(mb/4+b^2/8\). Compared with the target outside contribution \(2mb/5+b^2/25\), the first works for \(b\le5m/4\), the second for \(b\le30m/17\). The expectation therefore yields a cut attaining the sharp bound on the stated common range.
