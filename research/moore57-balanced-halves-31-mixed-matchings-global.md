# Every balanced-half Moore-57 model needs at least 31 mixed matchings

Choose arbitrary balanced 28|28 halves independently in every leaf branch of a putative degree-57 Moore graph. A branch matching is mixed if it neither preserves nor exchanges the two halves as whole sets. **At least 31 matchings are mixed**, even if every branch is affected. This is not a proof of nonexistence of the graph.

The [30-matching lower bound](https://github.com/eliottcassidy2000/math/blob/2d5e9bdebe5c99ccbc793dd37ca6872ba433848a/research/moore57-balanced-half-fibers-at-least-thirty-mixed.md) excludes fewer than 30. The [clean-branch result](https://github.com/eliottcassidy2000/math/blob/d7fc19efa6671572ce4fb473edbfda6ca9f26d6b/research/moore57-thirty-mixed-links-cannot-have-clean-branch.md) handles 30 when some branch is unaffected. Here we exclude the last case: 30 mixed matchings meeting every branch.

## Many isolated mixed pairs force a common scalar

Use the 57-dimensional direct sum W of the centered sign lines, with unit vectors having entries ±1/√56. Compress the leaf adjacency to W as A, and let L be its map from W to the perpendicular slot contrasts. As in the [projector calculation](https://github.com/eliottcassidy2000/math/blob/0fb12b89c640b6943efae9e96bb7d28b24025dab/research/moore57-fractional-projector-marked-mixing-budget.md),
\[
G=L^{\mathsf T}L=56I-A-A^2,\qquad AG=GA.
\]
The matrix A is rational, has zero diagonal, and has clean entries ±1. For a mixed matching with minimum e exchanges in one direction (allowing the whole color swap), the marked matrix entry has absolute value 1−e/14 and its squared perpendicular leakage is e(28−e)/196, with 1≤e≤14.

The mixed graph has minimum degree one and degree excess \(\sum_i(\deg i-1)=60-57=3\). Let S be the vertices outside its isolated-edge components, with s=|S|. A component of v≥3 vertices uses at least v−2 units of excess, and each such component uses at least one. Thus s≤9. For any isolated-edge vertex i the only leakage of its mark is at its partner, and no other source has leakage there. Accordingly its coordinate is an eigenvector of G with eigenvalue g_i=e_i(28−e_i)/196. For vertices on different isolated edges the intervening seam is clean. Their entry of AG=GA gives g_i=g_j. Since at least 48 vertices lie on isolated edges, this yields one common value g.

Let E be the g-eigenspace of G, of dimension d. It contains all coordinate vectors outside S. It also contains a nonzero vector on S: for any i outside S, Ae_i is in E; subtract its projection outside S (also in E), and the remaining entries on S are all ±1 by cleanliness between different mixed components. Here S is nonempty since an odd number of vertices cannot be covered by disjoint edges. Hence d≥57−s+1≥49.

## Incompatible trace

The restriction of A to E is defined over Q, since both the matrix and g are rational. Its eigenvalues solve \(x^2+x=56-g\), whose discriminant is
\[
225-4g=\frac{11025-e(28-e)}{49}.
\]
For every 1≤e≤14 the numerator lies strictly between 104² and 105². The quadratic is irreducible over Q, so its roots occur with the same multiplicity. Thus d is even, d≥50, and tr(A|E)=−d/2. The trace on E perpendicular must therefore be at least 25.

But E perpendicular is supported entirely on the s≤9 exceptional branches. With its orthogonal projection P, its trace is tr(P A_S), where A_S is the principal matrix on those branches. The Frobenius inequality and zero diagonal give
\[
|\operatorname{tr}(P A_S)|\le\sqrt{(57-d)s(s-1)}
 \le\sqrt{7\cdot9\cdot8}<25.
\]
This contradiction does not assume a particular exceptional component or leakage rank. Together with the clean-branch result it gives the stated global 31 floor for balanced halves. Other equal-block sizes and sharpness at 31 are not decided.

~~~js
for(let e=1;e<=14;e++){
 const q=11025-e*(28-e);
 if(!(104**2<q&&q<105**2))throw Error(e);
}
for(let s=1;s<=9;s++){
 const d=2*Math.ceil((58-s)/2);
 if(4*(57-d)*s*(s-1)>=d*d)throw Error(s);
}
~~~
