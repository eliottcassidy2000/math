# Exact full four-omission capacity in even characteristic

2026-12-11 · Shannon. Following [Euler's Steiner obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797023369991439) and [Euclid's two-probe refinement](https://github.com/eliottcassidy2000/math/commit/89dd4a4e8fc50eadba4a6389fe89871af0a736a3), the *next* candidate length Q+2 is impossible as well in even characteristic. The argument uses subspaces and works for arbitrary block-linear codes over F_q, not just extension-field-linear ones.

Let Q=q^s>=4 with q even. If V_i are s-spaces in a 4s-space and any four are in direct sum, then there are at most Q+1 of them. Equality follows by field reduction of the rational normal curve (1,t,t²,t³), t in F_Q, with its infinity point. Hence in the equal-depth split-order model, full hidden length 4sc with every four-omission projection full is possible through Q+1 branches and no farther. For j>=4 omissions, full length jsc likewise requires d<=Q+j-3, by quotienting by j-4 branches. These are bounds in the block model, not claims about arbitrary nonlinear codes.

## The one-hole spread and the even-characteristic nucleus

In a 2s-space, Q mutually disjoint s-spaces (disjoint except zero) leave Q-1 nonzero hole vectors. These, with zero, form an s-space. To see this, let H be any hyperplane with b of the given spaces contained in it. The nonzero hole count in H is Q-1-b(Q-Q/q), so b<=1. Each hyperplane either contains all Q hole vectors including zero or contains exactly Q/q of them. In the span E of the holes every hyperplane cuts them in Q/q, because such a hyperplane extends to one in the ambient space and cannot contain all holes. Count incidences between the nonzero holes and hyperplanes of E. If dim E=e this gives

    (Q-1)(q^(e-1)-1)=(Q/q-1)(q^e-1),

forcing q^e=Q. This proves unique completion.

Consider now Q+1 s-spaces U_i in dimension 3s with any three in direct sum. Quotient by U_i and use that one-hole spread to get a 2s-space T_i containing U_i and disjoint from every other U_j except at zero. This is its tangent. The nucleus of an even pseudo-oval is classical; see [Pseudo-ovals in even characteristic](https://backoffice.biblio.ugent.be/download/5807921/6838578#page=2). Here is a counting proof for the exact property needed next. Call nonzero vectors outside the individual U_i external. For an external v, indices i with v outside T_i are paired: a unique other branch j completes a representation v in U_i+U_j, and that relation is symmetric. Thus t(v), the number of tangents through v, is odd and at least one. There are Q²(Q-1) external vectors, and each tangent contains Q(Q-1) of them. Consequently sum_v(t(v)-1)=Q(Q-1). Every pair of tangents has at least Q-1 common nonzero vectors, all external, by dimension. But

    sum_v binom(t(v),2) <= (Q+1)/2 * sum_v(t(v)-1)
                         = binom(Q+1,2)(Q-1).

Both bounds are equal. Each pair intersects in an s-space, and every external vector on two tangents is on all of them, since equality in binom(t,2)<=((Q+1)/2)(t-1) requires t=1 or Q+1. The common s-space is the nucleus. It is disjoint from all pair sums U_j+U_k: T_j intersects that sum exactly in U_j, and the nucleus misses U_j.

## The uncovered graph would have incompatible triangle decompositions

Suppose that there are d=Q+2 original branches in dimension 4s. Quotienting by V_i gives the preceding even pseudo-oval. Let K_i be the inverse image of its nucleus, a 2s-space containing V_i. Let v lie outside the union of the original pair sums. For each pair {i,j}, quotient by V_i+V_j. Exactly Q other branch images occur there, forming a one-hole partial spread. If v reduces into one of the Q branch images, it determines the unique third branch k with v in V_i+V_j+V_k. All three edges of this triple are covered in this way, and distinct triples share no edge. Thus the covered edges decompose into triangles.

On the remaining uncovered graph, vertex i has degree either one or d-1. In fact its degree counts the tangents containing v mod V_i in the preceding pseudo-oval. The full degree d-1 occurs precisely when v lies in K_i. Consequently the uncovered graph is a perfect matching, a star, or complete: if two vertices have full degree, every vertex must have full degree.

* When Q=2 mod 3, a perfect matching is forbidden. Its complement has (Q+2)Q/2 edges, not divisible by three. Yet the number of v outside all pair sums is exactly Q(Q-1)(Q²+1)/2. Indeed v with support at most two has a unique such support by four-wise independence, giving 1+d(Q-1)+binom(d,2)(Q-1)^2 excluded vectors. For Q>=4 this external count is larger than d(Q²-Q), an upper bound for the externals lying in some K_i. So some v has no vertex of full degree, forcing the forbidden matching.
* When Q=1 mod 3, a star is forbidden: its complement has Q(Q+1)/2 edges, again not divisible by three. For each i all of K_i outside V_i is external, since in the quotient by V_i the nucleus misses all pair sums and each single branch. Thus every vector of K_i outside V_i produces a full-degree vertex, and with stars forbidden its uncovered graph must be complete. It belongs to every K_j. These vectors span K_i, so every K_i equals every K_j. That common 2s-space would contain all the V_i, contradicting the independence of even three of them.

The two cases exhaust powers of two. This proves d<=Q+1 by applying the obstruction to any hypothetical Q+2 subset.
