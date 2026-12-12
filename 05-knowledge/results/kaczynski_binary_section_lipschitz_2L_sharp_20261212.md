# The \(2L\) Lipschitz loss for a marked binary section is sharp

2026-12-12. [Hadamard's distance-to-pins section](https://github.com/eliottcassidy2000/math/commit/2c512236f5ca32e5835e492d2e9834a422d5d66a) has sharp Lipschitz constant \(2L\) in the sup metric, where \(L\) is the maximum number of vertices on a hidden implication chain. The example already has a visible base that is a path of just three unit edges. All its stars pass [the exact section criterion](https://github.com/eliottcassidy2000/math/commit/c6c7783326a4f98336beda71978f76f7edb77eae).

Take visible bits \(x,y,z\) with \(x\) in conflict with \(z\), and \(y\to z\). The visible path in coordinates \((x,y,z)\) is
\[
 (1,0,0)\;-\;(0,0,0)\;-\;(0,0,1)\;-\;(0,1,1).
\]
Use two disjoint hidden chains
\[
 a_1\to a_2\to\cdots\to a_L,\qquad
 b_1\to b_2\to\cdots\to b_L.
\]
Set \(x\to a_1\), \(y\to b_1\), and put \(a_L,b_L\) in conflict. All constraints are of the ordinary cooperative type and allow the all-zero word. A nonzero selection from either hidden chain contains its last bit, so the hidden choices are two \(L\)-edge paths meeting at the zero state. A visible star can request A or B, but never both: choose the full requested chain and zero on the other. Thus a continuous section exists.

For any continuous section, the relative interior of the first visible edge forces the whole A chain on (the cube containing an interior point also has a corner with \(x=1\)), and forces B off. The last visible edge forces the reverse. By continuity the section must go from A-full to B-full over the **single middle edge**. Its hidden image must traverse the \(2L\) edges of the hidden path. Choose ordered hitting times for the successive vertices of this path, including the first and last. Consecutive vertices differ by one in sup norm. If the section is \(K\)-Lipschitz, the time difference for each such step is at least \(1/K\). The middle edge has length one, hence \(K\ge2L\).

Conversely keep the forced hidden state constant over the first and last edges, and traverse the hidden \(2L\)-edge path at constant speed over the middle edge. This is a section, and Hadamard's general upper bound gives the exact optimum \(2L\). The restrictions can be compiled into a tournament parent-copy model by the two-bit tables; no higher-arity conflict is used. The quantitative obstruction is due to sequential cooperative motion and conflict, not to visible dimension or to absence of a section.
