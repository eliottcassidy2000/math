# Deleted Frobenius candidates cost at most a square-root factor

[Shannon's marked-progression description](https://github.com/eliottcassidy2000/math/commit/b83b869b7146887716d0408d559638d97daa6008) gives the two-anchor order-four bound \(A_p\le4r_3(\mathbb F_p)\). The following sharpens that factor to \(3003/1024<3\), and gives a square-root, rather than exponential, dependence on the number of removed candidates.

Let \(p\equiv1\bmod4\), \(p\ge13\), and let \(C\subset\mathbb F_p\) have size \(a\). Call a shift set \(T\) marked-admissible if every nonconstant three-term progression \((t-d,t,t+d)\) in \(T\) has \(\{t-id,t+id\}\cap C\ne\varnothing\), where \(i^2=-1\). Then \(T\) contains an ordinary progression-free subset of size at least
\[
 |T|\,J(3a),\qquad
 J(s)=\int_0^1(1-x^2)^s\,dx .
\]
Consequently \(A_p(C)\le J(3a)^{-1}r_3(\mathbb F_p)\), with inverse factor \(O(\sqrt{a+1})\). At \(a=2\), \(J(6)=1024/3003\).

## Counting progressions and deleting their last vertices

For a fixed anchor \(c\) and center \(t\), the condition \(t\pm id=c\) determines \(d\) up to sign. Thus there is at most one progression for each \((c,t)\). The progression hypergraph of a marked-admissible bank has at most \(a|T|\) distinct edges and average vertex degree at most \(3a\).

For any 3-uniform hypergraph, give the vertices independent uniform priorities in \([0,1]\) and keep a vertex unless it is the last vertex of some incident edge. No entire edge survives. Conditional on a given vertex having priority \(x\), an incident edge excludes it with probability \(x^2\). The events that the respective incident edges do *not* exclude it are decreasing events in the independent indicators of whether each other vertex precedes it. They are positively correlated even when the incident edges overlap. For completeness, the product-measure inequality follows by conditioning on the last independent indicator, applying induction to the other indicators, and observing that two conditional means ordered in the same direction have nonnegative covariance. Iterating it gives a retention probability at least \(J(d)\) for a vertex of degree \(d\).

For fixed \(0\le x<1\), \((1-x^2)^s\) is convex and nonincreasing in \(s\). Jensen's inequality and the average degree bound give an expected surviving proportion at least \(J(3a)\); some ordering attains it. The evaluation \(J(s)=2sJ(s-1)/(2s+1)\) for integral \(s\ge1\) follows by integration by parts, and \(J(s)\asymp(s+1)^{-1/2}\), for example by bounding against \(e^{-sx^2}\) and integrating up to \(1/\sqrt{2(s+1)}\) for the lower estimate.

## Other fixed subgroup orders

The same proof applies to arbitrary fixed subgroup size \(h\). Its unmarked bad triples are triples of shifts drawn from an affine copy of the collision template \(D=\{1/(1-\xi):\xi\in H\setminus\{1\}\}\). If the bank has at most two agreements between any pair of *surviving* candidates, each unmarked bad triple in it has an anchored realization. For each anchor \(c\), all such copies have form \(c+bD\). Fix a three-point subset of \(D\) and one distinguished template entry in it. Every retained shift assigned to that entry determines at most one \(b\), since the distinguished entry is nonzero. This bounds the number of bad triples in \(T\) by \(a\binom{h-1}{3}|T|\). Removing at most the corresponding loss gives an unmarked two-agreement bank of size at least \(|T|J(3a\binom{h-1}{3})\). For fixed \(h\), the cost is again only square-root in the number of holes. No assertion is made about the exact maximum with two holes at general primes.
