# Total positivity of all integral bond units characterizes trees

The [single-specialization construction](https://github.com/eliottcassidy2000/math/blob/db169afdc7be1ff5d273d3f706ef6c4869ea673c/research/integral-bond-charges-single-algebraic-specialization.md) gives one distinguished positive real place. Over a totally real number field, requiring positivity at *every* real place introduces a sharp obstruction.

Let G be a finite connected simple graph with root r. A balanced vertex charge over O_K is totally positive on root-free bonds if each shore sum avoiding r, with both sides connected, is a unit positive at every real embedding of K. Such a charge over some totally real K exists if and only if G is a tree.

If G has a cycle, partition the cycle into three nonempty connected arcs. Attach all remaining vertices by a forest rooted at the cycle vertices, then contract each enlarged arc. The three connected parts form a triangle in the quotient. Name the part containing r the third; the other two shores and their union are bonds. Their charges are u, v and u+v. If all three are totally positive units in a totally real field of degree d, the inequality sigma(u+v) ≥ 2 sqrt(sigma(u)sigma(v)) at each embedding gives N(u+v) ≥ 2^d sqrt(N(u)N(v))=2^d. But a totally positive unit has norm 1. This contradiction needs only the triangle quotient, not three singletons.

Conversely, root a tree and put c(v)=1−number_of_children(v) away from the root and c(r)=−number_of_children(r). The total is zero and every root-free shore cut by one edge is a full descendant subtree with sum 1. These are exactly the root-free bonds. This works over Z with no extension.

Thus the chosen real place in the Petersen construction cannot be upgraded to total positivity over a totally real field. The obstruction distinguishes a three-part cycle seam from a one-edge separator. It does not rule out positivity at each real place of a field that also has complex places: the absolute norm can then absorb factors from the complex embeddings.
