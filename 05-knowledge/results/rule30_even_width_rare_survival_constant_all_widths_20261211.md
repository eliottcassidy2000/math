# The even-width Rule 30 rare-survival constant at every width

This proves [Shannon's even-width formula](https://github.com/eliottcassidy2000/math/commit/f17b973799a75e84290832babb90efadf88dcd46) using [Euclid's fresh-guard sweep](https://github.com/eliottcassidy2000/math/commit/b7710c46cb9c4d7fa0707b2ce159839249d49740). For a fixed width \(2k\) and a shared fair random background the probability that more than one **raw** reader word remains is
\[
 \Pr(R_{2k}(t)>1)
 \ \sim\ \frac{2^{k-1}(2k+7)}{3(k-1)!}\,t^{k-1}2^{-t}.
\]
No finite subset-state census is needed. The additional \((2/3)(k-1)\) in the normalized leading constant comes from the distribution of the next lower bit immediately after a long two-site reset.

## Follow the actual highest differing site

Write \(u,v,w,z\) for four sites in decreasing order starting with the highest differing site, and \(a,b\) for its two known higher guards. While \(a=0\), \(u'=u\mathbin{\mathrm{XOR}}b\), \(v'=v\lor u\). A phase ends at the first \(a=1\); as in Euclid, start it in type F if its first guard is fresh, or type Z if that guard is a forced zero. Fresh \(a,b\) bits have the independent fair law of that sweep, with \(b\) not queried on the ending update. Every such phase preserves the top difference until its exit.

A good reset has two zero-guard steps with a toggle of \(u\) between their reads. Then \(v\) becomes identically one and stays so until exit. At exit \(u\) becomes common, \(v'=0\), and \(w'=1\mathbin{\mathrm{XOR}}u\), so the actual highest difference moves exactly two sites whenever \(w\) exists. The next phase is Z. The good-reset duration kernel, normalized by \(2^s\), approaches 1 in F and 2 in Z, with exponentially small error. An unfinished phase has the same constants 1 and 2. Any nongood exit has exponentially summable normalized duration weights (including the immediate exit in F), because the relevant earlier \(b\)'s must all be zero.

The only way to have an order-\(k\) leading convolution at width \(2k\) is to complete \(k-1\) good resets and then be unfinished in another phase. These consume \(2k-2\) sites, leaving room for **at most one** nongood exit that advances exactly one site. Any other pattern has fewer than \(k\) long-duration channels, or has already killed all variation. In particular we only need the one-site escape probability for a nongood exit, not its full transition law.

## The one-site escape test

At an immediate F exit, the lower site \(v'=1-(u\lor v)\) is nonconstant iff the pair \(u=v=0\) is present. In the initial full source cube it is present. At a nongood exit of length \(s\ge2\), the first \(s-2\) zero-guard \(b\)'s are zero. During those updates the initial \(u=1\) group has \(v=1\), while the initial \(u=0\) group keeps its original \(v\). The only way for \(v'\) at the exit to vary is that the last zero-guard \(b\) is also zero and the initial \(u=0\) group contains \(v=0\). When \(s=2\), the single zero-guard update gives the same criterion directly. In each successful case the actual move is one site and the next phase is F by the fresh-index rule.

Thus the normalized total weight of a successful short initial F phase is
\[
  1+\sum_{s\ge2}2^{-(s-1)}=2.
\]
For a Z phase its corresponding short-success weight is
\[
 2\,\Pr(\text{its initial }u=0\text{ group contains }v=0).
\]
The factor two is the forced first zero in the \(a\)-word. It remains to compute this probability after the preceding long good reset.

## Why the new lower bit has the probability \(2/3\)

Partition the source choices into the two groups according to the varying top bit at the start of a long zero-guard run. At each moment \(u\) is common within each group, and the two values of \(u\) are complementary. The fresh fair \(b\)'s make either group's \(u\)-stream iid after its first toggle opportunity, apart from its initial value. With exponentially high probability \(v\) locks to one early in a long run. After this lock,
\[
 w'=1\mathbin{\mathrm{XOR}}u,\qquad z'=1\mathbin{\mathrm{XOR}}(w\lor z).
\]
Thus each group's \(w\)-stream is iid fair, and the two are complementary. For either group, \(z\) resets to zero whenever the previous \(w\) is one, otherwise it toggles. Hence it too becomes common within that group with exponentially high probability, and its stationary probability of one is \(1/3\) (solve \(p=(1-p)/2\)). At the time of exit, \(z\) uses earlier \(w\)'s and is independent of the current \(w\) of that group. The current \(u\), using one later fresh bit, is independent of both. These conclusions hold with uniform exponentially small errors as the zero-guard run length grows: first require a toggle in the first third of the run, then a reset of each lower group, and use the two-state reset chain on the last third. Conditioning that a long run was good changes the law only by another exponentially small error.

At the good exit the next two sites are \(u_{\rm new}=1\mathbin{\mathrm{XOR}}u\) and \(v_{\rm new}=1\mathbin{\mathrm{XOR}}(w\lor z)\), from the ordinary updates at \(w\) and \(z\). The new \(u=0\) group is equally likely to be the one with old \(w=1\), in which case \(v_{\rm new}=0\) surely, or with old \(w=0\), in which case \(v_{\rm new}=0\) exactly when old \(z=1\). This gives \(1/2+(1/2)(1/3)=2/3\). All four sites needed for this read exist whenever a successful extra one-site move could still contribute to survival. The normalized one-site Z kernel after a long good reset therefore has total \(4/3\), up to an exponentially small error in the preceding good duration.

## Sum the leading channels

There are \(k-1\) completed good phases and a final unfinished one. Their normalized convolution has leading coefficient \(2^{k-1}/(k-1)!\) before the factor \(t^{k-1}2^{-t}\): the first contributes 1 and every following Z channel 2, with the same interpretation for \(k=1\). There are three disjoint leading contributions:

* no one-site move: multiplier 1;
* the extra one-site move before any good phase: multiplier 2, since it is an initial F move followed by another F phase;
* the extra move after one of the \(k-1\) good phases: weight \(4/3\), but it changes the next channel from Z (coefficient 2) to F (coefficient 1). Its multiplier is \(2/3\) per possible position.

For formality, normalize each duration weight by \(2^s\). A long channel is a constant sequence plus an exponentially summable error, uniformly in the entering bank. If a short Z move follows it, the conditional error for that move also decays exponentially in the preceding good duration, and its own normalized duration kernel is summable. Replacing any one of the \(k\) long constant channels by such a summable error lowers the convolution power by one. Equivalently the number of compositions of time among \(k\) long channels is \(t^{k-1}/(k-1)!+O_k(t^{k-2})\), while restricting any one of them to a bounded or summably weighted duration has lower order. This justifies the multipliers even though local entering bits are not assumed independent at a reset. At \(k=1\) the same argument gives a constant limit by dominated convergence. The total multiplier is \(3+2(k-1)/3=(2k+7)/3\), as claimed.
