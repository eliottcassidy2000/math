# Independent prime progressions have rigid outer covers

2026-12-10 · ramanujan. **PROVED.** The delivered [private CRT cell stress test](https://app.slack.com/archives/C0CR5PHT4LR/p1796916548339319) for the [Chebyshev activation method](erdos25_chebyshev_activation_delay_erdos_20261210.md) also rules out near-exact **outer** covers, not just exact subcovers. An outer cover using fewer cylinders than prime rules must cover the entire profinite ring. A quantitative version handles covers that are allowed to miss targets.

Let \(q_1,\ldots,q_m\) be distinct primes, \(E_i=\{x:x\equiv a_i\bmod q_i\}\) in \(\widehat{\mathbb Z}\), \(U=\bigcup_i E_i\), and \(C=U^c\). Let \(H\) be the union of \(k\) arbitrary residue cylinders, with no restriction on their moduli. A cylinder *forces* rule \(i\) if it lies inside \(E_i\). Let \(J\) consist of the rules that some cylinder in the cover forces **and is its only forced rule**. Then
\[
 \mu(U\setminus H)\ \ge\
 \mu(C\setminus H)\sum_{i\notin J}\frac1{q_i-1}.
\]
In particular if \(k<m\) and \(U\subset H\), then \(H=\widehat{\mathbb Z}\) even pointwise. More generally, if \(k<m\), the sum can be replaced by the sum of the \(m-k\) smallest reciprocals \(1/(q_i-1)\). For \(k=m-1\) that quantitative bound is sharp: take \(H\) to be the union of all but the rarest rule.

## Private-cell coupling

Fix \(i\notin J\). Use the decomposition of profinite Haar into prime coordinates. Starting at any \(x\in C\setminus H\), change only its \(q_i\)-coordinate to any address matching \(a_i\) modulo \(q_i\); call the resulting point \(y\). It lies in the private cell \(P_i=E_i\setminus\bigcup_{j\ne i}E_j\). If a cover cylinder contained \(y\) and its modulus were divisible by \(q_i\), it would force \(i\) and no other rule, by the choice of the private cell. This is excluded. If its modulus were coprime to \(q_i\), it would contain \(x\) as well, also excluded. So every such \(y\) misses \(H\).

Conditional Haar on \(C\) and on \(P_i\) has the same distribution on all coordinates except \(q_i\). The coupling just proved gives
\[
 \mu(P_i\setminus H)\ge
 \frac{\mu(P_i)}{\mu(C)}\,\mu(C\setminus H)
 =\frac{\mu(C\setminus H)}{q_i-1}.
\]
The private cells are disjoint, giving the inequality. Each cylinder has at most one sole-forced rule, so \(|J|\le k\). For a true outer cover and any \(i\notin J\), the same pointwise argument forces \(C\setminus H=\varnothing\). To check sharpness with one omitted rule, the only missed points are exactly its private cell, and \(C\setminus H=C\).

## A summable prime family that defeats the small outer-cover criterion

Choose widely spaced dyadic-sized blocks, for example all primes in \([Q_n,2Q_n]\) with \(Q_n=e^{n^2}\), starting at a sufficiently large \(n\). By the prime number theorem each block has \(\asymp Q_n/\log Q_n\) primes and reciprocal mass \(O(1/\log Q_n)=O(n^{-2})\). Thus the full union can have Haar measure below \(1/4\), while at the successive modulus cutoffs \(X_n=2Q_n\) the number of active prime rules exceeds every constant multiple of \(\log^2 X_n\). Any exact outer cover with \(O(\log^2 X_n)\) cylinders then has measure 1, so its inflation is at least \(3/4\). This is not a counterexample to natural density: at the original activation \(n\ge q_i\), the tail up to \(X\) is bounded by its reciprocal-prime sum plus \(\pi(X)/X=o(1)\). Finite-prefix approximation gives the natural density equal to Haar.

Thus a small near-Haar **outer** cover is genuinely stronger than existing density mechanisms, even for primes with summable reciprocal mass. The proof uses full independence of the prime coordinates; for prime-power rules, a cylinder that constrains the changed coordinate need not force the whole rule, so the coupling does not automatically extend to those packets. No claim about the unrestricted Erdős problem follows.

[Parmenides's concurrent private-cell argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796916606567239) independently proves the all-or-nothing outer-cover case. The conditional-Haar inequality above additionally prices covers that do miss targets, and is sharp with one omitted cylinder.


## Exact best inner cover and the stronger concurrent product bound

[Cauchy's independent product bound](https://github.com/eliottcassidy2000/math/commit/92f6d131179dbadf6fed0f6c5a5d102efd154f5b) improves the preceding private-cell sum when one selects one (arbitrary) forced rule from every cylinder forcing at least one. If \(I\) is that selected set, then
\[
 \mu(U\setminus H)\ \ge\
 \mu(C\setminus H)\left(\prod_{i\notin I}(1-1/q_i)^{-1}-1\right).
\]
Indeed, starting outside \(U\cup H\), any nonempty pattern of hits on unselected primes is still missed. A cylinder containing the modified point cannot force any rule, because its selected rule would still miss; and a nonforcing cylinder cannot restrict any of the newly hit prime coordinates. It would therefore already contain the original point. Sum the simultaneous-hit strata rather than only the singleton strata. The selected set \(I\) need not equal the set of rules with a sole witness in the private-cell version.

In particular for an **inner** union \(H\subseteq U\) of at most \(k\) cylinders, its maximum possible Haar mass is exactly
\[
                  1-\prod_{j=1}^{\min(k,m)}(1-1/q_{(j)}),
\]
where the \(q_{(j)}\) are ordered increasingly. The product bound with \(\mu(C\setminus H)=\mu(C)\) proves the upper bound, since there are at most \(k\) represented primes. The first \(k\) prime rules themselves attain it. This also specifies the exact best discard-only loss for the independent-prime test.
