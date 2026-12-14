# The sharp first escape gap for an affine arc, and its two-offset read

Let G be a k×m matrix over F_q with every k columns independent, k≥2 and m>k. For a forbidden word b define A(b) to count row-code words differing from b at every coordinate. Let A_0=A(0). The [affine parity census](https://github.com/eliottcassidy2000/math/blob/5686ba80cc20ab7cb451c91d8a5aac29dca10079/research/grassmann_arc_affine_forbidden_symbol_escape_and_sharp_parity_20261214.md) shows that the direction of departure from A_0 is (−1)^k. Here is the exact first positive departure:
$$
 (-1)^k(A(b)-A_0)\ \ge\ \binom{m-2}{k-1}\quad(b\text{ not in the code}),
$$
with equality **exactly at Hamming distance one** from the code. In particular a full direction set of q+1 affine lines in a plane cannot jump from zero escapes to just one (unless q=2): the sharp minimum nonzero number is **q−1**, attained exactly by breaking all-line concurrency in one position.

## A deletion–restriction proof of the gap

For an affine arrangement H of this type, put
$$
 S(H)=\sum_{x:j_x\ge k}\binom{j_x-1}{k-1},\qquad
 \delta(H)=S(H)-\binom{m-1}{k-1},
$$
where j_x is the number of forbidden equalities at x. The inclusion–exclusion identity is (−1)^k(A(b)−A_0)=δ(H). Delete a chosen hyperplane H_*. At each point of H_*, increasing the old multiplicity by one adds binom(j_old−1,k−2) to S, zero when j_old<k−1. Therefore the increment is exactly S for the arrangement of the m−1 traces on H_*. Its rank is k−1 and every k−1 induced normals is independent (lift a relation and include the normal of H_*). In rank one, the induced hyperplanes are points and coincidences are allowed. By Pascal subtraction,
$$
 \delta(H)=\delta(H\setminus H_*)+\delta(H|H_*).
$$
If H is not concurrent, its restriction to *every* chosen H_* is not concurrent: a common point there would lie on every original hyperplane.

Rank one has δ at least 1 for a nonconcurrent arrangement. When m=k+1, all k-fold intersections in a nonconcurrent arrangement are distinct, so δ=1. Otherwise keep some nonconcurrent k+1 subarrangement (fix k hyperplanes and add one missing their meet) and delete a hyperplane outside it. Both terms above are nonconcurrent. Induction gives binom(m−3,k−1)+binom(m−3,k−2), the asserted first gap.

A pencil of m−1 hyperplanes with one outlier attains it: the point of concurrency contributes binom(m−2,k−1), and the binom(m−1,k−1) intersections involving the outlier are all distinct and each contributes one. Conversely, when m=k+2, if there is no point on m−1 hyperplanes every k-fold intersection has multiplicity exactly k, giving δ=k+1 instead of k. For m≥k+3, equality in the chosen deletion requires the remaining arrangement to have an (m−2)-pencil. Let x be its center. If H_* misses x, no k of those pencil traces can meet in H_*; even with the one old outlier, the maximum trace multiplicity is at most k. For rank k−1≥2 this contradicts equality on the restriction, which would require m−2≥k+1 concurrent traces. For k=2 the m−2≥3 pencil traces are distinct points, contradicting rank-one equality (exactly two distinct points). Thus H_* must join the pencil. At m=k+1 every noncodeword is at distance one because any k symbols can be fitted, completing the equality classification.

For m≥k+2 there are exactly q^k m(q−1) forbidden words attaining this nearest nonconcurrent value: take the one-coordinate changes of all codewords. The Hamming balls of radius one are disjoint because two distinct words of the row code agree on at most k−1 positions.

## Exactly two bad coordinates: the remaining integer is a secant count

If the distance of b from the code is two, move a nearest codeword's point to the origin, so s=m−2 forbidden hyperplanes form a pencil there and the two remaining hyperplanes H₁,H₂ do not pass through the origin. Let B be the number of points of H₁∩H₂ on exactly k−1 pencil hyperplanes. Then the exact signed escape gap is
$$
 \delta(H)=\binom{s-1}{k-1}+\binom{s}{k-1}-B.
$$
To see it, first add H₁ to the pencil (the first-gap case). On H₂ the traces of the s pencil hyperplanes have no k-fold concurrence, so their S is binom(s,k−1). Restricting them further to H₁∩H₂ of dimension k−2, no point can meet k pencil hyperplanes, and every choice of k−2 has exactly one intersection. The S increment there is binom(s,k−2)−B: each (k−1)-fold intersection combines k−1 counted (k−2)-subsets into weight k−2. After the concurrent baseline subtracts the binom(s,k−2) term the formula follows. For k=2 this same calculation is the point check: H₁∩H₂ either lies on one pencil line or does not, and adding the last trace contributes zero or one respectively.

Equivalently normalize the two outlier equations to g₁(x)=g₂(x)=1. Then B counts (k−1)-subsets of the pencil normals whose span contains the marked vector g₁−g₂. This vector cannot belong to the span of k−2 pencil normals (that would give a dependency among k original columns). Thus two of the counted supports cannot share a (k−2)-subset: their union would have k independent columns, and the common span would be just that of the common subset. In particular
$$
 0\le B\le \left\lfloor \frac{\binom{s}{k-2}}{k-1}\right\rfloor .
$$
The marked difference of the two normalized outliers is essential; knowing only that the word has distance two does not give B. In a plane B is one exactly when the line through the center and the two-outlier intersection has a direction present in the bank. It cannot have either outlier's direction, so a full direction set gives B=1 and the exact distance-two escape count 2q−4 whenever such a word exists.

This is a finite affine comparison and a deletion–restriction stability law, not a result about more general non-MDS column banks or cross-prime gluing. The replay exhausts 160,645 affine cosets in 28 extended Reed–Solomon configurations, including 6,440 distance-two cases.

## A full conic sees one quadratic character after two offsets

For rank k=3 take the full projective conic bank, with normals (1,t,t²) for t∈F_q and (0,0,1) at infinity. Move the two outlier labels to 0 and infinity by the projective action on the parameter line. Then the normalized difference vector has form ν=(r,0,s), r,s nonzero. The span of the normals at distinct t,u in F_q^* contains ν exactly if tu=−s/r: the line through those normals has equation (tu,−(t+u),1)·x=0. So the secant count is the number of distinct unordered pairs of the involution t↦−s/(rt):
$$
 B=\begin{cases}
 (q-3)/2,&q\text{ odd and }-s/r\text{ a square},\\
 (q-1)/2,&q\text{ odd and }-s/r\text{ a nonsquare},\\
 (q-2)/2,&q\text{ even}.
 \end{cases}
$$
Thus on odd fields there are precisely two possible distance-two signed gaps, differing by one: (q−2)²−B. For odd q≥7 both occur, and the two classes have equal size: a distance-two word has a unique nearest codeword because the code distance is q−1≥6, and for each pair of outlier positions the nonzero normalized error ratio is equidistributed between squares and nonsquares. Over even q the gap has only one value at distance two. The quadratic character refers to the *marked ratio*, not to the size of the bank.
