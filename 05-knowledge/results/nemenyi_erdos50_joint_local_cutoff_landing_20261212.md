# A joint local prime-tail law across nearby cutoffs

For [Erdős #50](https://conjectures.io/problems/erdos50-erdos-50), the independent tail's local crossover scale differs from the earlier [exceedance crossover](https://github.com/eliottcassidy2000/math/commit/4e1286c3b89a363efd18aabdb1332aadf56b48ba). On the local scale, moving the cutoff translates all surviving landing windows relative to one another and imposes a separate minimum-deficit condition on the near-endpoint route.

Write \(T_u=\sum_{p>u}X_p\log(p/(p-1))\), with independent \(\Pr(X_p=1)=1/p\). Fix \(k\ge2\); put \(L=\log y,\delta=L^{-1/(k-1)}\). Choose any finite \(0=s_0\le s_1\le\cdots\le s_r=S\) and fixed windows \(a_i<b_i\). Set \(u_i=y(1+s_i\delta)\) and define
\[
 A_i=\{k+a_i\delta<u_iT_{u_i}\le k+b_i\delta\},\qquad
 A=\max_i(a_i-ks_i),\quad B=\min_i(b_i-ks_i).
\]
Then
\[
 \frac{L^{k+1}}{\delta}\,\Pr\left(\bigcap_i A_i\right)
 \longrightarrow
 J_k(B-A)_+
 +\frac{\bigl[(-A-kS)_+^k-(-B-kS)_+^k\bigr]_+}{(k!)^2}.
\]
Here \(J_k\) is the density at \(k\) of the \((k+1)\)-fold convolution of \(dx/x\) restricted to \(0<x<1\), divided by \((k+1)!\), as in [the local one-cut theorem](https://github.com/eliottcassidy2000/math/commit/7b17c6bf7901333bfb2a00bdba25de843fe98b79). If \(B<A\), the simultaneous event is actually empty for all sufficiently large \(y\). For two identical windows this happens once the displacement parameter exceeds their width divided by \(k\).

## 1. A pathwise constraint

On the first event, \(yT_y=k+O(\delta)\). If any selected prime lies between \(y\) and the last cutoff, the final scaled tail loses \(1+O(\delta)\) or more before multiplying by \(1+S\delta\), making the final event impossible. Thus every simultaneous event has **no selected prime** in \((y,u_r]\). In its absence the tails themselves are identical. Their scaled constraints then give, in the original \(yT_y\) coordinate, the intersection window \(k+\delta(A,B]\) up to \(O(\delta^2)\) endpoint shifts. This proves the strict empty-window assertion without probabilities.

## 2. Retained-prime calculation

As in [the thin-window analysis](https://github.com/eliottcassidy2000/math/commit/d57e7a808c5931609e19ea11eee442baf74f3778), keep scaled jumps \(x_p=y\log(p/(p-1))\) at least \(L^{-D}\), with \(D>k+4\). The omitted mean is \(O(L^{-D-1})\), so its probability of exceeding \(\eta\delta\) is \(o(\delta L^{-k-1})\) for fixed \(\eta>0\). The mean number of retained selections is \(\Lambda=O(\log L/L)\). Counts at least \(k+3\) have probability \(O(\Lambda^{k+3})=o(\delta L^{-k-1})\); fewer than \(k\) cannot land near \(k\). With exactly \(k+2\) one jump must be macroscopic, so pin that jump to an interval of width \(O(\delta)\) after fixing the other ones. The effective PNT bounds its intensity by \(O(\delta/L)\). The other \(k+1\) marks cost \(O(\Lambda^{k+1})\), again negligible. The probability of excluding extra retained selections tends uniformly to one for any fixed tuple.

With \(k\) jumps, use the compact near-endpoint coordinates \(d_j=(1-x_j)/\delta\) on any qualifying tuple. The cutoff condition is \(d_j>S+o(1)\) for every jump. The intersection window requires their sum to lie in \([-B,-A)\), up to the negligible endpoint padding and the discarded-tail buffer. Each coordinate has prime intensity asymptotic to \(\delta/L\) times Lebesgue measure, by PNT in polylogarithmic-width windows. The remaining simplex-slab volume, divided by \(k!\) for unordered primes, gives the second term because \((\delta/L)^k=\delta/L^{k+1}\). Boundary slabs vanish as \(\eta\to0\).

With \(k+1\) jumps bounded away from 0 and 1, all survive the cutoff and the original window supplies the convolution slice density times its effective width \(\delta(B-A)_+\). The thin-slab limit follows by summing the last variable over an interval given the others: effective PNT controls those intervals uniformly on compact jump bands, and their normalized widths converge off the measure-zero boundary of the outer integration. The faces can be removed as follows. If the smallest jump is in a dyadic band of size \(t\), the other \(k\) jumps are within \(O(t+\delta)\) of 1. Pin one of those \(k\) to the landing interval of width \(O(\delta)\). The error after normalization is bounded by \(O(\sum_t(t+\delta)^{k-1})\) over dyadic \(L^{-D}\le t\le\gamma\), tending to \(O(\gamma^{k-1})\) since \(\delta^{k-1}\log L\to0\). If all jumps exceed \(\gamma>0\) and one is within \(\nu\) of 1, pin a different jump and obtain \(O_\gamma(\nu)\). Taking \(\nu\downarrow0\), then \(\gamma\downarrow0\), leaves the full density \(J_k\). The same bounds handle the endpoint padding as the buffer tends to zero.

## 3. The first integer, strictly from above

For \(k=1\), let \(\delta=L^{-\theta}\) with fixed \(\theta>0\), and take all \(a_i>0\). Define \(A,B\) as before with \(k=1\). The joint probability, divided by \(\delta\log L/L^2\), tends to \(\theta(B-A)_+\). Indeed the [one-cut first-integer law](https://github.com/eliottcassidy2000/math/commit/d57e7a808c5931609e19ea11eee442baf74f3778) applies to the reduced window. To see that forbidding removed primes leaves its leading term unchanged, sum over a selected prime from the cutoff shell, whose total weight is \(O(\delta/L)\). Its scaled jump is \(1+O(\delta)\) and at most \(1+O(1/y)\). The remaining sum must be in \([c\delta,C\delta]\) for some positive \(c,C\) (use \(a_0>0\)), so every remaining jump is at most \(C\delta\). Those jumps have expected total \(O(\delta/L)\); Markov gives \(O(1/L)\) to cross \(c\delta\). The shell-event correction is therefore \(O(\delta/L^2)\), smaller by the logarithmic factor. The degenerate width \(B=A\) follows by a vanishing fixed buffer in the one-cut law.

There is also an **exact second term** when \(0<A<B\). In the notation of this section,
\[
 \frac{L^2}{\delta}\Pr\left(\bigcap_i A_i\right)
 =\theta(B-A)\log L+(B-A)-(B+S)\log(B+S)+(A+S)\log(A+S)+o(1).
\]
The single-cut term is [Parmenides's second-order calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797039416352569). The moving cutoff shifts the finite logarithmic correction by \(S\), while leaving the leading logarithm unchanged.

Indeed, subtract events in the reduced window with a selected shell jump. Use the same polylogarithmic truncation, now taking the discarded-tail buffer \(o(\delta/\log L)\) and the floor small enough that its Markov error is \(o(\delta/L^2)\). A qualifying shell event with at least three retained marks costs \(O((\delta/L)(\log L/L)^2)=o(\delta/L^2)\): the shell has intensity \(O(\delta/L)\), then use the factorial moment for two other marks. A single shell mark cannot reach an above-one window with \(A>0\). Thus at this order there is exactly one shell jump \(1-\delta d\) with \(0\le d\le S+o(1)\) and one small jump \(\delta t\) with \(A+d<t\le B+d\). Their prime intensities are asymptotic to \((\delta/L)\,dd\) and \(dt/(Lt)\) on the respective compact coordinates. There is no permutation divisor, since the two roles have disjoint scales. The normalized subtraction is therefore \(\int_0^S\log((B+d)/(A+d))\,dd\). Evaluating it cancels the original endpoint-log terms and replaces \(A,B\) by \(A+S,B+S\). The pathwise window shift of order \(\delta^2\) makes no contribution at this precision: for exactly two retained marks pin the macroscopic jump to that strip, giving \(O(\delta^2\log L/L^2)\), with the other visible-count cases negligible as in the one-cut argument.

These are joint local laws for the independent prime tail. No assertion about cancellation or positivity of derivative in the full totient distribution follows.
