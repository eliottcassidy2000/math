# Erdős #50: a weighted forest controls the full large-cancellation tail

2026-12-10. Extends [Euler's two-edge bound](erdos50_single_high_prime_cancellation_quarter_cutoff_20261210.md) and the single fixed-multiplier bound in [reduced-denominator marks](erdos50_reduced_denominator_deficit_20261208.md). The point is to control arbitrarily many **distinct lost primes**, with *no* restriction on the incident graph.

Use \(Y=h^{-1}\), the independent Bernoulli prime-factor head \(Z_Y=\sum_{p\le Y} B_pw(p)\), \(w(p)=-\log(1-1/p)\), \(\Pr(B_p=1)=1/p\), and landing \(\mathcal A=\{Z_Y\in t+hI\}\) for fixed bounded \(I\). Assume only centered linear growth of the full law at \(t\). For each selected \(p>P\) record
\[
d(p)=\max\bigl(\{v_p(q-1):q>p,\ q\le Y,\ B_q=1\}\cup\{0\}\bigr).
\]
Let \(W_P=\sum_{p>P}B_p d(p)\). In particular \(W_P\) dominates the number of canceled prime labels above \(P\) in the reduced Euler denominator. For every fixed integer \(D\ge1\),
\[
 \Pr(\mathcal A,\ W_P\ge D)\ll_{t,I,D}(1+\log Y)^D
 \bigl(P^{-D-2}+hP^{-D}\bigr),\qquad 2\le P\le Y .
\]

Thus under a positive finite derivative at \(t\), above \(Y^{\alpha}\) with \(\alpha>1/(D+2)\), the total large-cancellation depth is at most \(D-1\) on all but \(o(h)\) of the landing mass. Equivalently, for fixed \(j\), the \(j\)-th largest canceled label has log-height at most \(1/(j+2)+o_{\mathbb P}(1)\) in units of \(\log Y\), conditional on landing. At \(P=Y^{1/(D+2)}(\log Y)^b\), the exceptional mass is still \(o(h)\) for \(b>D/(D+2)\). This gives a full upper envelope on the lost labels; it does not yet control the signed distribution of the surviving ones.

## Extract one outgoing witness per source

On \(W_P\ge D\), select distinct sources \(p_i>P\) and integer depths \(d_i\ge1\) with sum \(D\) and \(d_i\le d(p_i)\), and one target arrow of depth at least \(d_i\) from each source. Afterwards every vertex has at most one outgoing edge, and every arrow increases its prime. The resulting undirected graph is a forest of in-trees: a maximal vertex on an undirected cycle would receive both incident edges, forcing some other vertex of the cycle to have two outgoing edges. Equivalently, each finite component has a unique sink and all arrows point there. There are no isolated nodes in the witness. With at most \(D\) arrows, there are finitely many choices of shape and assigned depths independently of \(P,Y\).

For every internal vertex \(v\), the label \(q_v\) satisfies
\[
q_v=1+k_v\prod_{u\to v}q_u^{d_u},\qquad k_v\ge1.
\]
The distinct child labels are primes, so their powered congruences combine by CRT. A shape, the leaf labels, and these integer multipliers determine every other label. We may then discard the prime or distinctness constraints for an upper bound on the number of candidates, but every actual assigned label is still at least the minimum label.

## Delete all vertices together, then vary just one leaf

The smallest label \(p\) is a leaf. Put it in a dyadic shell \(M<p\le2M\), with every other label \(\ge M\). Freeze all other leaf labels and the multipliers. Every label along the unique path from \(p\) to its root is an increasing smooth function of the real variable \(p\) by the displayed recursion; outside that path the labels are fixed. Consequently the deleted shift \(\sum_v w(q_v)\) is decreasing with derivative magnitude at least \(|w'(p)|\gg M^{-2}\). For each fixed residual position the shifted landing condition restricts \(p\) to \(O_I(1+hM^2)\) integer candidates. Every contributing displacement is \(O_D(1/M)\); the head measure of the common residual neighborhood is \(O_{D,I,t}(1/M)\). To see the last bound, restore the independent tail past \(Y\); Markov's inequality and \(\sum_{p>Y}p^{-1}w(p)=O(1/Y)\) give a fixed positive chance of a shift \(O(h)\), and use centered linear growth of the full law.

Exact deletion of all the chosen vertices gives the product of their odds \(\prod_v(q_v-1)^{-1}\) times the shifted landing with those bits absent. Drop absence for the bound, so all candidate sums are integrated against the **same** head law. The uniform weight bound is
\[
 \prod_v(q_v-1)^{-1}
 \ll_D \prod_{\rm internal\ v}k_v^{-1}
         \prod_{\rm nonroot\ u}q_u^{-d_u}
         \prod_{\rm leaves\ u}q_u^{-1}.
\]
For each frozen leaf sum over integer labels \(q\ge M\), gaining \(O_D(M^{-d_u})\); the one varying leaf instead contributes \(O_D(M^{-d_p-1})\) per candidate. All other nonroot factors are at most \(M^{-d_u}\). Each multiplier sum is at most \(1+\log Y\), and there are at most \(D\) of them. After freezing and summing, the uniform odds budget is \(O_D(M^{-D-1}(1+\log Y)^D)\). Multiply by the candidate count and residual mass, then sum geometrically in \(M\ge P\). This proves the claim for all shapes at once.

The single-witness reduction is essential: the entire divisibility graph can contain undirected cycles. We keep one outgoing comparison per lost source because that is sufficient for the denominator and restores a genuine tree calculation, without assuming the original graph is a forest.

## Uniform bonus: distinct losses down to \((\log Y)^K\), any \(K>1\)

For this weaker observable than the full edge count, a witness does not require arbitrary DAGs or label-order patterns. Order the children and components of the forest by any fixed convention. It is now one plane rooted forest from at most \(C^D\) potential shapes: add a common auxiliary root, bound the number of vertices by \(2D+1\), and encode by the two-symbol depth-first contour. The ordered positive edge depths summing to \(D\) have at most \(2^D\) possibilities; mark the minimum leaf at a further cost \(2D\). There is no requirement to pre-order all primes globally, and no factorial growing with \(D\). The count covers every witness even if its shape has multiple ordered representations.

The deletion calculation is uniform with a prefactor \(O_{t,I}(D(C\log Y)^D)\) as long as \(D/P=o(1)\): the residual window is \(O(D/M)\); the inverse-power integer sums for the leaves cost at most an absolute constant per leaf; and the lower derivative bound uses the smallest prime alone. Therefore with \(P=(\log Y)^K\), \(K>1\), and \(D=\lceil c\log Y/\log\log Y\rceil\), any \(c>1/(K-1)\) gives \(o(h)\). The same remains true with \(Z_Y\) replaced by the inherited head below \(Y/\log Y\), provided the landing normalization is valid there, because its independent restored tail has mean \(O(h)\). This \(K>1\) cutoff is for total *per-source depth* or lost labels, not the number of all arrows. The full edge observable can be larger and uses the different DAG count.
