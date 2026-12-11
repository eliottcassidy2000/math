# Erdős #50: a near-derivative bound with an arbitrary early prefix and two exceptional terminal primes

**PROVED restricted weight bound.** A good middle run can now be counted from a subpower-sized early product, allowing up to two terminal primes that need not obey a good-step upper bound. The product does **not** have to land at its first denominator crossing. The first terminal prime still needs a lower bound; this is not a bound for arbitrary interrupted runs or a resolution of [Erdős #50](https://conjectures.io/problems/erdos50-erdos-50).

Let \(K=K(h)\ge1\) be an integer and \(Y=Y(h)\ge1\), with \(\log K+\log Y=o(\log(1/h))\). Fix \(0<\epsilon<1/4\) and \(\eta>0\), and assume \(2\epsilon+\eta<(1-\epsilon)^2\). Consider the event that independent \(1/p\)-selection contains a finite set of at most \(K\) primes whose product \(\prod(1-1/p)\) is within \(h\) of \(3/4\) and whose increasing prime sequence has this decomposition:
* an arbitrary beginning of product at most \(Y\);
* a middle run, possibly empty, of single steps \(Q^{1-\epsilon}\le p\le16Q\), where \(Q\) is the preceding prime product;
* zero, one, or two terminal primes; when present the first is \(\ge Q^{1-\epsilon}\) at the end of the middle run, but neither has an upper restriction.

Then the probability of the event is at most
\[
 h^{\,1-(2\epsilon+\eta)/(1-\epsilon)^2-o(1)}.
\]
The parameter loss can be made arbitrarily small by taking the fixed \(\epsilon,\eta\) small. No \(o(h)\) estimate follows.

## 1. Count the middle states before a cutoff

Put \(Z=h^{-1/(1-\epsilon)}\), and at a prefix write \(A=\prod(p-1),\ Q=\prod p,\ D=4A-3Q\). For a prefix at the end of a middle step that has \(Q\le Z\), any remaining primes are at least \(Q^{1-\epsilon}\). Indeed the next one is either a good middle step or the first terminal prime; if there are none the remainder is zero. The remaining change in \(\prod(1-1/p)\) is at most \(K/Q^{1-\epsilon}\). From the actual \(h\)-landing,
\[
 |D|\le4hQ+4K Q^\epsilon \le 4(K+1)Q^\epsilon.
\]
The same bound is valid on either side of \(3/4\). On a middle transition from \(Q,A,D\) to \(Q'=Qp\le Z\), the next numerator is \(Dp-4A\), so it must lie in an interval of length \(O(KQ^{2\epsilon})\), since \(p\le16Q\). All witnesses omit 2 for small \(h\); in particular no prefix numerator is zero. Hence there are \(O(KQ^{2\epsilon})\) possibilities for \(p\), even if primality is dropped in this count.

Set \(\delta=(2\epsilon+\eta)/(1-\epsilon)\) and \(M=(cK)^{1/\eta}\), with an absolute sufficiently large \(c\). For \(Q\ge M\), the sum of \(p^{-\delta}\) over the eligible transitions is at most
\[
 C K Q^{2\epsilon} Q^{-(1-\epsilon)\delta}\le1 .
\]
A high starting state either comes from an arbitrary initial prefix product \(\le Y\), or is the first crossing of \(M\) by a middle step and has product \(\le16M^2\). The increasing prime prefix is determined by its product. Thus there are at most \(Y+16M^2\) possible high starting states. From each of them, total \(Q^{-\delta}\) over descendants at any fixed depth before exceeding \(Z\) is at most one by the branching inequality. There are at most \(K\) depths, and each such \(Q\le Z\) has weight at least \(Z^{-\delta}\). Including the at most \(M\) low states gives at most
\[
 M+(K+1)(Y+16M^2)Z^\delta
 =h^{-\delta/(1-\epsilon)-o(1)}
\]
possible preterminal prefixes. This counts possible states of actual witnesses; it does not condition on a favorable observed prefix.

## 2. A late denominator crossing can be truncated

If the middle run never crosses \(Z\), its ending state is counted above and has at most two remaining primes. If it crosses at prime \(p\), use as the prescribed state the prefix immediately *before* \(p\) and treat \(p\) as its one terminal completion. Everything after \(p\) can be dropped: the next prime, if any, is at least \(Q^{1-\epsilon}\ge1/h\) for the already crossed \(Q\), and at most \(K\) such factors change the product by at most \(Kh\). Thus in either case an original witness implies that some counted prefix and at most two arbitrary additional selected primes land within \((K+1)h\).

Apply the [uniform terminal-pair bound](erdos50_terminal_pair_derivative_scale_erdos_20261211.md) to each counted prefix, with tolerance \((K+1)h=h^{1-o(1)}\). Its joint probability, including the prefix itself, is at most \(h^{1-o(1)}\), uniformly. Multiplying by the deterministic prefix count proves the bound. The unsolved class includes witnesses whose first terminal factor is substantially below the good-step lower scale, or which have many late interruptions; and even for the class here a subpower loss does not establish a derivative.
