# Circulation reduces the cost of a proper induced copy in a Markov layer carrier

2026-12-12 · **PROVED** for the ordered separator-fixing layer template with incomparable signatures. This strengthens the [iid copy-density theorem](https://github.com/eliottcassidy2000/math/commit/12aadb9a9ef61924bb8cefc22a35b4b6adfac910); it imposes no signature model on the physical Rule 30 cone.

Let the layer word be a finite irreducible Markov chain on \(q\ge2\) incomparable signatures, transition matrix \(P\), stationary law \(\pi\). Induced child embeddings require an exact signature match. Almost surely the best upper density of a proper induced self-copy fixing the separator is \(1/R\), and greedy attains this as a limit, where
\[
 R=\sum_{x,y}\pi_xP_{xy}\,\mathbb E_x T^+_y,\qquad
 T^+_y=\inf\{n\ge1:X_n=y\}.
\]
It applies to periodic chains as well. Its spectral form is
\[
 R=q-1+\operatorname{tr}P
       -4\sum_j\frac{\gamma_j^2}{1+\gamma_j^2}.
\]
Here \(\pm i\gamma_j\) are the pairs of nonzero eigenvalues of \(C=S^{-1/2}KS^{-1/2}\) on the mean-zero subspace of \(L^2(\pi)\), where \(S=(2I-P-P^*)/2\), \(K=(P^*-P)/2\), and \(P^*\) is time reversal. In particular reversible chains have \(R=q-1+\operatorname{tr}P\). At the same self-loop total, nonreversible circulation **strictly increases** the best copy density relative to the reversible value.

## Greedy matches and the correct source clock

Fix the first omitted layer index \(j\) and take the greedy increasing layer map \(F\) with that first skip. It is pointwise minimal among such maps, just as in the iid case. The previously matched target signature is \(X_{i-1}\). Also \(F(i-1)\ge i\) after the first skip, so the requested \(X_i\) is already known in the filtration through the stopping time \(F(i-1)\). The strong Markov property at this time gives conditional waiting time \(T^+_{X_i}\) started from \(X_{i-1}\); when the two signatures agree this is a positive **return** time, not zero. The finite irreducible chain supplies uniformly bounded second moments for these hitting and return times. The martingale strong law then identifies \(F(n)/n\) with the almost-sure limiting average of those conditional means. The ordinary Markov ergodic theorem gives the displayed traffic average \(R\). A countable intersection over first-skip positions makes the optimal upper density simultaneous over all proper separator-fixing induced maps. Starting outside stationarity changes no limit. The statement also holds in exterior vertex density up to layer boundaries by taking the ergodic average of the layer sizes in both words.

## Resolvent and sign of the correction

Let \(\Pi=\mathbf1\pi^T\), \(Z=(I-P+\Pi)^{-1}\). The one-step hitting equations, or \((I-P)Z=I-\Pi\), give
\[
 \mathbb E_xT^+_y=\frac{Z_{yy}-Z_{xy}+\mathbf1_{x=y}}{\pi_y}.
\]
For \(x\ne y\) the expression solves the ordinary hitting problem with boundary value 0 at \(y\) before adding the diagonal term. At \(x=y\), one extra step in its equation gives \(1/\pi_y\).

Average this identity with weights \(\pi_xP_{xy}\). The first term gives \(\operatorname{tr}Z\), the second \(-\operatorname{tr}(P^*Z)\), the diagonal term \(\operatorname{tr}P\). Thus, with \(A=I-P\),
\[
 R=\operatorname{tr}_{\mathbf1^\perp}(A^* A^{-1})+\operatorname{tr}P,
\]
where \(\mathbf1^\perp\) is the \(L^2(\pi)\) centered subspace. The symmetric part \(S\) of \(A\) is positive definite there by the Dirichlet form and irreducibility. Since \(A=S^{1/2}(I+C)S^{1/2}\), the trace is that of \((I-C)(I+C)^{-1}\), an orthogonal Cayley transform. Each skew pair contributes \(2(1-\gamma_j^2)/(1+\gamma_j^2)\), and each zero direction contributes 1. This proves the formula and strictness unless \(P=P^*\).

## Sharp examples

* For iid signatures \(P=\Pi\), \(\operatorname{tr}P=1\); thus \(R=q\), recovering the frequency-independent iid answer for an antichain. For \(P=(1-\varepsilon)I+\varepsilon\Pi\) one gets \(R=2q-1-(q-1)\varepsilon\); the worst possible limiting density infimum is \(1/(2q-1)\), approached as \(\varepsilon\downarrow0\). A deterministic irreducible cycle has \(R=1\), which is maximal possible density. Conversely \(R=1\) forces every observed transition to have hitting time 1 almost surely, hence each row has exactly one successor.
* For three uniformly frequent types in cyclic order, let \(s\) be the hold probability and \(a,b\) the clockwise/counterclockwise probabilities. The centered eigenvalues of \(P\) are \(s-(a+b)/2\pm i\sqrt3(a-b)/2\), so
\[
 R=2+3s-\frac{4(a-b)^2}{3(1-s)^2+(a-b)^2}.
\]
At the identical hold rate \(s=1/4\), the reversible law \(a=b=3/8\) has copy density \(4/11\). The purely clockwise law \(a=3/4,b=0\) has density \(4/7\). Both have the same frequencies and the same hold probability at every state. This isolates circulation rather than either marginal density or local stickiness.

## Dictionary and independent archive transfers

* **Objects, moves and readout.** The layer carrier maps to the transition law on its typed word; the increasing induced self-map scans first hits. It preserves exact child signatures and separator orientation, not elementary embeddability. The quantified readout is best density among proper images. A one-letter census loses the full traffic law, and even the diagonal of the transition law loses the skew correction. The three-type example is a fixed-marginal test.
* [Even tournament saddle through a skew resolvent](https://github.com/eliottcassidy2000/math/commit/9cd05d77adf14d31a9100ed362e9f36e04f643ac): combining a directed operator and its adjoint can turn a naive scalar estimate into a skew-sensitive formula. The Cayley transform here is an exact trace for copy density, not a tilted Hamilton saddle.
* [Entropy dual of directed mark budgets](https://github.com/eliottcassidy2000/math/commit/495407fbdcd57dffb4c11d019f89ec5d38c68e0a): an edge traffic readout can carry information not in its endpoints. Here the first-hit time is weighted by directed \(\pi_xP_{xy}\), not by two independent draws from \(\pi\).
* [Fermat factors from unweighted Frobenius-orbit incidence](https://github.com/eliottcassidy2000/math/commit/f25e8737588a2abd4606b8f3fda73cbbe944d0ba): check what a coarser read really preserves. The example here gives an opposite outcome: equal stationary markings cannot reconstruct the ordered first-hit readout. No factorization, arithmetic identification, or parity-tower realization is claimed.
