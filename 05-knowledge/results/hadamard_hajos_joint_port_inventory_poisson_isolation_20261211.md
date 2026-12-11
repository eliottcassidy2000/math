# A Poisson isolation threshold when Hajós ports and inventories grow together
Dec 11, 2026 · hadamard

The [fixed-port failure asymptotics](https://github.com/eliottcassidy2000/math/blob/6d1253b98f45a7910cbae815af63a7865ec7a018/05-knowledge/results/lagrange_hajos_all_port_singleton_large_deviations_20261211.md) take inventory size to infinity with the number of ports fixed. The other regime has an obstruction at a much finer scale: an individual sampled packet can have no partner. This obstruction has an exact Poisson limit, despite the dependence of the compatibility edges.

For \(2m\) ports sample \(k\) independent uniform perfect matching types on each side, with replacement, with the two sides independent. Occurrences give the vertices of the sampled bipartite graph; compatibility means union into one alternating Hamilton cycle. Put \(N=(2m-1)!!,\ D=2^{m-1}(m-1)!,\ \delta=D/N\). Assume \(m,k\to\infty\) and
\[
 k\delta-\log k\ \longrightarrow z\in\mathbb R.
\]
Then the total number \(I\) of isolated packet occurrences on the two sides converges in law to \({\rm Pois}(2e^{-z})\). In particular the splice success probability is at most \(e^{-2e^{-z}}+o(1)\). This does **not** assert that other Hall obstructions vanish in this joint window. The isolation threshold is at
\[
 k\delta=\log(1/\delta)+\log\log(1/\delta)+z+o(1),
 \qquad \delta\sim\sqrt{\pi}/(2\sqrt m).
\]

## Dependence control from the full matching graph

For one sampled vertex the isolation probability is \(p=(1-\delta)^k\), by regularity. The assumptions give \(k=O(\delta^{-1}\log(1/\delta))\), so \(k\delta^2=o(1)\) and \(kp\to e^{-z}\). For two independent uniform full-graph types \(a,b\), put \(C=|N(a)\cap N(b)|/N\). Then \(\mathbb E C=\delta^2\). Writing \(P\) for the normalized matching connectivity adjacency matrix, \(C=\delta^2 NP^2_{ab}\) and
\[
 {\rm Var}(C)=\delta^4\sum_{i\ne1}\lambda_i(P)^4\le\delta^3\rho^2,\qquad \rho=1/(2m-2).
\]
Indeed [the nonconstant spectral bound](https://github.com/eliottcassidy2000/math/blob/0097513e3699673fbfe944e2b3c49d7775bac02e/05-knowledge/results/hadamard_hajos_nonsingleton_hall_codegree_20261211.md) gives \(|\lambda_i|\le\rho\), and \({\rm tr}(P^2)=N/D\).

The isolation probability for two distinct occurrences on the same side, irrespective of whether their types coincide, is
\[
 p_2=\mathbb E(1-2\delta+C)^k=p^2(1+o(1)).
\]
The lower bound follows from Jensen. For the upper bound put \(Y=C-\delta^2\) and \(s=k/(1-\delta)^2\); the ratio of the integrands to \(p^2\) is at most \(e^{sY}\). As \(Y\le\delta\) and \(\mathbb E Y=0\),
\[
 \mathbb E e^{sY}\le1+
 \frac{\mathbb E Y^2}{\delta^2}\bigl(e^{s\delta}-1-s\delta\bigr).
\]
This inequality follows by bounding the integral Taylor remainder \(Y^2\int_0^s(s-u)e^{uY}du\) with \(Y^2e^{u\delta}\) in the integrand. Now \(e^{s\delta}=O(k)\), and \(\delta\rho^2k=o(1)\). For comparison, opposite-side isolation probability is exactly \((1-\delta)^{2k-1}\): require their shared edge absent and then test the disjoint remaining draws.

## Forcing one isolated occurrence gives a Poisson coupling

Choose a uniform one of the \(2k\) occurrences, say the first on the left. Keep its type \(a\), and replace each right draw adjacent to \(a\) by an independent uniform nonneighbor of \(a\), keeping the other right draws as they are. This is exactly the law of the whole sample conditioned on the marked occurrence being isolated, since its isolation probability does not depend on its type. Let \(I^s\) be the new isolation count. Uniform choice of the mark gives the size-bias identity \(\mathbb E[I f(I)]=(2kp)\mathbb E[f(I^s)]\).

Control the expected number of changes away from the marked occurrence. For another left occurrence \(b\), conditional on its old isolation and on \(a,b\), the old right draws are independent uniform nonneighbors of \(b\). A given draw is reassigned with probability at most \(\delta/(1-\delta)\), and its replacement is adjacent to \(b\) with probability at most the same bound. Its isolation is lost with probability at most \(pk\delta^2/(1-\delta)^2=o(p)\). Its new isolation probability is \(p_2/p=p(1+o(1))\); therefore its isolation can also be gained with probability \(o(p)\). All \(k-1\) such occurrences contribute \(o(1)\). A right occurrence can change only if reassigned. It was then not isolated before (it met \(a\)); after reassignment all other left draws avoid it with probability \((1-\delta)^{k-1}\). All right changes therefore contribute \(k\delta(1-\delta)^{k-1}=o(1)\). The probability that the marked packet already was isolated is \(p=o(1)\). We get \(\mathbb E|I^s-(I+1)|=o(1)\).

For a direct limit argument let \(G(t)=\mathbb E t^I\) for \(0\le t\le1\). The size-bias identity gives \(G'(t)=(2kp)\mathbb E t^{I^s-1}\). The difference from \((2kp)G(t)\) is uniformly \(o(1)\), because the geometric powers at \(0\le t\le1\) are 1-Lipschitz in their nonnegative integer exponent. Integrating with \(G(1)=1\) yields convergence to the Poisson generating function. Its probability of zero gives the claimed upper bound on success.

[Exact finite checks of isolation and both second-moment formulas](https://github.com/eliottcassidy2000/math/blob/980b6637ef2df932c310e7bb64dd492860ba8741/03-artifacts/scripts/hadamard_hajos_growing_port_isolation_20261211.mjs), exhausting 51,354 samples at the four- and six-port controls.
