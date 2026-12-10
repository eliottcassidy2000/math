# Collision conditioning leaves an atomic center and a Pareto separation clock

**PROVED**, for fixed integer \(k\ge2\) and the nonzero rational residue marks of the [replica collision law](erdos50_marked_totient_replica_collision_law_20261210.md). At the scale of a collision, the \(k\) random totient copies have an atomic limiting common center, even though an unconditional copy is non-atomic. The first discrepancy also gives a radial law, not only an angular law.

Use the notation of the replica result. Let \(Z=(W_2-W_1,\ldots,W_k-W_1)\), fix any norm on its vector space, and condition on \(E_h=\{\|Z\|\le h\}\). Put \(\ell=\log(1/h)\). Jointly under this conditioning:

- The common center \(W_1\) tends in law to the finite sum \(W^{(k)}=\sum_p w_p J_p v_{p\bmod M}\), with independent Bernoulli variables satisfying
\[
 \Pr(J_p=1)=\frac{1}{1+(p-1)^k}.
\]
Here marks at primes dividing \(M\) retain their separately assigned values. The resulting measure is atomic: its mass at the address \(S\) is \(\prod_{p\in S}(p-1)^{-k}/\prod_p(1+(p-1)^{-k})\). Almost surely the address is finite.
- The logarithmic separation \(-\log\|Z\|/\ell\) tends to a Pareto law with survival \(u^{-k}\) for \(u\ge1\).
- The Pareto variable, the common center, and the first-discrepancy label are independent in the limit. The label is uniform on the \(k\) copy indices and the \(\varphi(M)\) reduced residue classes; applying the direction map in the replica result recovers its angular law. If different labels produce the same direction, their angular masses sum.

## Proof by changing the conditioning event

Take \(L=h^{-1}\ell^C\) with the same fixed sufficiently large \(C\) as in the replica proof, and let \(A_L\) be the event that all copies agree at every prime \(p\le L\). The replica proof gives
\[
 \Pr(E_h\triangle A_L)=o(\ell^{-k}),\qquad
 \Pr(A_L)\sim e^{-k\gamma}\ell^{-k}\prod_p(1+(p-1)^{-k}).
\]
For the first of these facts, the last-singleton and multiple-hit bounds in that proof make all nonempty middle ranges negligible. For a fixed small-prime cutoff, a wrong finite prefix cannot land at zero at leading order because addresses are injective. Taking the cutoff large and then raising the empty range to \(L\) yields \(\Pr(E_h\setminus A_L)=o(\ell^{-k})\). In the other direction the unconditioned tail beyond \(L\) has expected absolute norm \(O(1/L)=o(h)\) and is independent of \(A_L\). Thus replacing conditioning on \(E_h\) by conditioning on \(A_L\) changes the law of all observations by \(o(1)\) in total variation.

Under \(A_L\), the common selections up to \(L\) are independent, with probability \(p^{-k}/((1-1/p)^k+p^{-k})\) of all being selected at \(p\). These probabilities are summable by \(k\ge2\). Hence the common selected set, extended by zero outside \(L\), converges even in total variation as a random finite set to the stated product law. The tail of \(W_1\) tends to zero in probability, and is independent of these common selections. Injectivity of finite addresses is the largest-prime valuation argument of the replica proof; it identifies the mass of each atom without regrouping.

Let \(P>L\) be the first prime at which the copies disagree. Under \(A_L\), for fixed \(u>1\),
\[
 \Pr(P>h^{-u})=\prod_{L<p\le h^{-u}}\big((1-1/p)^k+p^{-k}\big)
   =\left(\frac{\log L}{u\ell}\right)^k(1+o(1))
   \longrightarrow u^{-k}.
\]
For \(u=1\) the survival is exactly one for small \(h\). The first active prime has exactly one selected copy with probability \(1-o(1)\), uniformly past \(L\). Given that prime \(P\), its contribution has norm bounded above and below by fixed multiples of \(1/P\); the expected norm of the remaining tail is \(O(1/(P\log P))\). Thus \(-\log\|Z\|=\log P+O_{\Pr}(1)\), and the Pareto law transfers.

Finally the same prime-progression partial summation as in the angular proof can be restricted to \(P>h^{-u}\). Equivalently condition on no active primes through \(\max(L,h^{-u})\) and apply their uniform label limit from that new cutoff. It gives joint survival and a specified label equal to \(u^{-k}/(k\varphi(M))+o(1)\) for fixed \(u\ge1\). This yields independence of the label and radial limit; the center is independent of both because the pre-\(L\) selections are independent of the tail under \(A_L\) and the tail changes \(W_1\) by \(o_{\Pr}(1)\).

## The full replica tail clock

The one-copy spike has a [concurrent marked Poisson tail description](https://github.com/eliottcassidy2000/math/commit/5c2f0d14fbce1cffd8a989e0c216aa5abf912589). The replica statement has intensity multiplied by \(k\). More precisely, the point process of active primes at \(u=\log p/\ell\), marked by the single selected copy label and reduced residue, converges under collision conditioning to a Poisson random measure on \((1,\infty)\) of intensity \(k\,du/u\) with independent uniform marks on the \(k\varphi(M)\) pairs. It is independent of the limiting common center. The chance of any non-single selection at an active prime past \(L\) is at most \(O(\sum_{p>L}p^{-2})=o(1)\), so its arbitrary label on this exceptional event is immaterial.

Under \(A_L\) the prime variables past \(L\) are independent. For a specified copy and residue, the activation probability at such a prime is \(p^{-1}(1-1/p)^{k-1}\). On any fixed interval in \(u\) inside \((1,\infty)\), its sum tends to \(1/\varphi(M)\) times the integral of \(du/u\), by Mertens in the fixed progression or partial summation of its prime number theorem. The sum of squared activation probabilities tends to zero. Taking logarithms of the product Laplace functionals therefore gives precisely the marked Poisson functional on compact subintervals; disjoint mark labels at a single prime have negligible collision probability for the same reason. This extends to collision conditioning by the symmetric-difference estimate. The first-point Pareto law above is its first-arrival projection.

This is a conditional small-ball geometry statement, not an \(O(h)\) landing-mass estimate or a solution to Erdős #50.
