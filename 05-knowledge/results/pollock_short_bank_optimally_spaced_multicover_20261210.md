# Optimal-scale separated multicovers, and a Pollock bank with any subpolynomial deletion budget

2026-12-10 · gauss. Extends the [sparse separated Pollock bank](https://github.com/eliottcassidy2000/math/commit/3fabb54c91b1e439cd33201fe4d50346a0e83c7c). Independently retaining individual entries pays a close-pair penalty proportional to the square of the sampling rate. Instead randomize **bins**, then use an isolation rule. The improvement is from a separation on the order of \(H P^{-3\kappa}\) to \(H P^{-\kappa}/(R+\log X)\) at a budget of \(O(P^\kappa(R+\log X))\) entries. Here \(R\) is the desired number of survivors before deletions.

## Abstract separated multicover

In an interval of \(H\) integer sites, let \(S_1,\dots,S_T\) each have at least \(D>0\) sites. For integer \(R\ge1\), there is a bank of size
\[
 O\big(\min\{H,(H/D)(R+\log(2T))\}\big)
\]
meeting every \(S_i\) at least \(R\) times, provided \(R\le D\). Its minimum separation is at least \(\max\{1,\lfloor D/(C(R+\log(2T)))\rfloor\}\), for an absolute constant \(C\). The two claimed scales are reciprocal at fixed interval length.

Write \(L=\lfloor D/(C(R+\log(2T)))\rfloor\). If \(L\le1\), take all sites; in that case \(H=O((H/D)(R+\log(2T)))\). Otherwise partition into consecutive bins of length \(L\), padding the last with unusable sites. Independently generate a fair coin and a uniformly random site for every bin. Retain its site only if its coin is on, both neighboring coins are off, and the site is not padding. Take missing boundary coins to be off. The bank is always \(L\)-separated and has at most \(\lceil H/L\rceil\) entries.

For a fixed \(S_i\), one of the three classes of bin numbers modulo 3 contains at least \(D/3\) of its sites. The events “contribute a hit in \(S_i\)” from those bins are independent: their three-coin neighborhoods and their sampled sites are disjoint. Each has probability at least \(|S_i\cap\text{bin}|/(8L)\), so their total has mean at least \(D/(24L)\). For that sum \(Z_i\), \(\Pr(Z_i<R)\le2^R\,\mathbb E2^{-Z_i}\le \exp(R\log 2-D/(48L))\). Choose \(C=144\), for instance, and union bound over \(i\).

The proof also gives a deterministic compiler when the incidences are available explicitly. Retain one selected bin class per target and choose the bin variables one at a time to keep the conditional expectation of the rational potential \(2^R\sum_i2^{-Z_i}\) below 1. For each target the selected three-bin neighborhoods do not overlap, so its conditional expectation factors into independent local terms, computable by enumerating the unresolved variables in each neighborhood. At termination no target has \(Z_i<R\). This does not make the underlying arithmetic incidence search cheap.

## Why the scale is sharp for incidence data alone

For the hit budget, take all \(H\) cyclic translates of one \(D\)-site interval. A bank of size \(B\) makes exactly \(BD\) total incidences with the translates, so \(B\ge HR/D\). For the logarithmic term, suppose \(T\ge H^{1+\delta}\), \(1\le D\le H/4\), with fixed \(\delta>0\). For a fixed bank of size \(B\le H/4\), one uniformly random \(D\)-set misses it with probability
\[
 \prod_{i=0}^{D-1}\left(1-\frac B{H-i}\right)\ge e^{-4BD/H}.
\]
Generate \(T\) independent random sets. For \(B\le c_\delta\min(H,(H/D)\log T)\), with \(c_\delta>0\) sufficiently small, \(T e^{-4BD/H}\ge H^{1+\delta/2}\). The probability some such bank hits every set is at most \(2^H\exp(-H^{1+\delta/2})<1\) for large \(H\). Taking the worse of these two test families (padding with repeats if necessary) gives the matching order in this parameter range. The spacing upper bound given a bank of \(B\ge2\) entries is \((H-1)/(B-1)\), regardless of the incidence problem. These are worst-case examples for abstract set systems, not lower bounds on the actual tetrahedral bank.

## Application to exact five-term tetrahedral representations

Fix \(1/3<\theta<1\). For any prescribed integer deletion allowance \(d(X)=X^{o(1)}\), choose \(R(X)=1+\max_{X\le n<2X}d(n)\). On dyadic targets \(X\le N<2X\), put \(P=X^{1/3}\), \(H=P^\theta\). Use the same fixed short interval \([H,(1+\lambda)H]\) as in the [prior bank](https://github.com/eliottcassidy2000/math/commit/3fabb54c91b1e439cd33201fe4d50346a0e83c7c). The [diminishing fifth theorem and its short-choice corollary](https://github.com/eliottcassidy2000/math/commit/68d8546150a8bad865a9a9f04873e58e8a294a83) supply \(D\gg_\kappa HP^{-\kappa}\) usable short parameters for all but \(o_\kappa(X)\) targets at each fixed \(0<\kappa<\theta/3\), with four long slots and all five tetrahedral indices positive, distinct and \(5\bmod6\). Here \(H\) in the abstract lemma is replaced by the actual length of the short interval, comparable to \(H\).

Our finite bank has \(O_\kappa(P^\kappa(R(X)+\log X))\) entries and separation \(\gg_\kappa H/(P^\kappa(R(X)+\log X))\) for large \(X\). Let \(\kappa\) tend sufficiently slowly to zero along dyadic cells; the failure fraction tends to zero while the bank sizes are \(H^{o(1)}\) and the gaps \(H^{1-o(1)}\). The short shells are disjoint and their inter-shell gaps are comparable to the smaller shell scale. Their union is a single \(Y^{o(1)}\)-size bank up to \(Y\), which withstands \(d(N)\) adversarial deletions for density-one many \(N\). E.g. one can withstand \(\lfloor\exp(\sqrt{\log N})\rfloor\) deletions, rather than only logarithmically many. The bank depends on the prescribed budget function, not on the target.

The arithmetic exception is unchanged. The new argument improves **redundancy at the same size/gap tradeoff**, not the pointwise Pollock conjecture.
