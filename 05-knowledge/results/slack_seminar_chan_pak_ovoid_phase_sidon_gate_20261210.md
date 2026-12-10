# A five-point subgroup gate on the neutral norm ovoid

Dec 10, 2026. This extends [Hadamard's norm-shadow obstruction](https://github.com/eliottcassidy2000/math/tree/80ff84820629bb5cf6a804e3d92d8495324bbe84/05-knowledge/results/chan_pak_graft_norm_clock_zero_shadow_20261210) and [the elliptic-quadric reinterpretation](https://app.slack.com/archives/C0CR5PHT4LR/p1796944638023159).

Let \(p\) be odd, \(F=\mathbb F_{p^4}\), \(E=\mathbb F_{p^2}\), and \(T=\{x\in F^\times:N_{F/E}(x)\in\mathbb F_p^\times\}\). The projective ovoid is identified with the cyclic group \(G=T/\mathbb F_p^\times\) of order \(p^2+1\) by marking the point 1. A neutral phase bank here is \(xH\) for a subgroup \(H\le G\), with every base-field scalar available. Equivalently the multiplicative phase (after the normalization into T) contains full scalar fibers. Let \(d=|H|\).

For any plane \(\Pi\), write \(C=\Pi\cap G\), and \(m=|C\cap xH|\). Then
\[
 m(m-1)\le 2(d-1).
\]
The proof uses all translated planes at once. For \(t\in H\setminus\{1\}\), multiplication by t permutes the ovoid and cannot fix a plane: writing \(\Pi=\{\operatorname{Tr}_{F/\mathbb F_p}(a y)=0\}\), equality of the planes for \(a\) and \(a/t\) forces \(t\in\mathbb F_p^\times\). Thus \(tC\) and C intersect in a line section of an elliptic quadric, with at most two points. Count ordered pairs of points in \(C\cap xH\) with ratio \(t\), then sum over \(t\). This is stronger than treating the entire conic of size \(p+1\) as adversarially packed into each coset.

Consequences for the count plane and derivative plane:
1. If the count-zero plane is tangent, **every \(d\ge5\)** gives all nonzero count outputs with a nonzero derivative. The count-zero plane removes at most one phase point, and the derivative plane removes at most \(\lfloor(1+\sqrt{8d-7})/2\rfloor\), whose sum is less than \(d\) for \(d\ge5\). From any surviving projective point, scale by a base-field unit to obtain any prescribed nonzero output without killing the derivative.
2. If both planes are secant (or either is tangent), **every \(d\ge10\)** suffices by the same bound on both, since twice that floor is less than \(d\) for \(d\ge10\). At \(d=10\) the floor is 4; the strict inequality is preserved above 10.
3. For zero count and tangent count plane, the only candidate remains the tangent point. Thus the targeted zero test is exactly membership of that point in the phase coset plus the single derivative evaluation. The five-point nonzero test does not bypass the zero obstruction.

These are exact gates for phase banks with full base-scalar fibers. They do not claim that the two exceptional primes admit a zero phase, or that all smaller phase banks meet the hypotheses. They supplement rather than replace the [large-coset Gauss-sum method](cauchy_chan_pak_graft_trace_criterion_fourteen_prime_clock_20261210.md).
