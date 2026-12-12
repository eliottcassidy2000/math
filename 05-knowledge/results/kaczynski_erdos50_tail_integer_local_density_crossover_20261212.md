# Local jump-density crossover at integer thresholds of the Erdős #50 prime tail

2026-12-12. [Euler's integer-threshold exceedance law](https://app.slack.com/archives/C0CR5PHT4LR/p1797039209973949) is a cumulative tail statement. A shrinking **interval** tests a different crossover: near a positive integer \(k\ge2\), the width at which the \(k\)- and \(k+1\)-jump mechanisms compete is \((\log y)^{-1/(k-1)}\), rather than the cumulative \((\log y)^{-1/k}\).

Let \(X_p\) be independent Bernoulli variables with mean \(1/p\), \(T_y=\sum_{p>y}X_p\log(p/(p-1))\), \(L=\log y\), and \(h=L^{-1/(k-1)}\), for a fixed integer \(k\ge2\). For fixed real \(a>b\),
\[
 \boxed{\quad
 \frac{L^{k+1}}h\,\Pr\{k-ah<yT_y\le k-bh\}
 \ \longrightarrow\
 (a-b)J_k+\frac{(a_+)^k-(b_+)^k}{(k!)^2}.
 \quad}
\]
Here \(a_+=\max(a,0)\) and
\[
 J_k=\frac{1}{(k+1)!}
 \int_{\substack{x_1,\ldots,x_k\in(0,1)\\0<k-\sum_{i=1}^k x_i<1}}
 \frac{1}{k-\sum_{i=1}^k x_i}\prod_{i=1}^k\frac{dx_i}{x_i}.
\]
This is a local law for the **independent tail**, not the head-packet local law or a solution of [Erdős #50](https://conjectures.io/problems/erdos50-erdos-50).

## Remove the small tail with a shrinking buffer

Write \(w_p=y\log(p/(p-1))\le1+O(1/y)\), and keep marks above \(w_p>L^{-B}\) for a sufficiently large fixed \(B\). Their total intensity is \(O(\log L/L)\). The expected mass of all discarded marks is \(O(L^{-B-1})\) by partial summation. Choose a buffer \(\eta=L^{-C}=o(h)\) with \(B\) large enough that Markov's inequality makes the probability of discarded mass above \(\eta\) equal to \(o(hL^{-k-1})\). Thus it suffices to prove the retained-mark formula with endpoints perturbed by \(o(h)\).

Fewer than \(k\) retained marks cannot hit. More than \(k+1\) are negligible **at the local scale**, not just at the cumulative scale. Fix a sufficiently large \(R\); more than \(R\) retained marks have probability \(o(hL^{-k-1})\) by factorial moments of their total intensity. For \(k+2\le r\le R\) some jump is bounded below by a positive constant depending only on \(k,R\). Fix the other \(r-1\) jumps; this distinguished prime then lies in a scaled interval of length \(O(h)\) in a fixed compact band. Its Bernoulli intensity is \(O(h/L)\), by the [classical prime number theorem remainder](https://arxiv.org/pdf/2105.05317#page=2). The other \(r-1\) choices cost \(O((\log L/L)^{r-1})\), hence the result is negligible.

## Exactly \(k\) or exactly \(k+1\) retained marks

With exactly \(k\) marks all their deficits from 1 are \(O(h)\). On this band the weighted prime measure in coordinates \(u_p=(1-w_p)/h\), multiplied by \(L/h\), converges to Lebesgue measure on compact nonnegative intervals, again by the classical remainder. The region \(b\le\sum u_i<a\) has volume \(((a_+)^k-(b_+)^k)/k!\). Forgetting order supplies another \(1/k!\), and \((h/L)^k=hL^{-k-1}\). Requiring no other retained marks changes the contribution by \(1+o(1)\), and repeated primes in the product measure are negligible by the bound on the largest individual atom.

With \(k+1\) marks, first restrict every jump to a fixed interval \([\rho,1+O(1/y)]\), \(\rho>0\). Fix \(k\) variables and use the prime theorem for the last on its interval of length \((a-b)h\). Its scaled location is \(k-\sum x_i\). Integrating the other \(k\) variables gives the displayed surface integral truncated away from zero. The boundaries at \(\rho\) and 1 have zero product measure; a fixed band around them can be shrunk after the limit. The uniform prime interval estimate justifies this Fubini argument at shrinking \(h\). Distinctness and the absence of other retained marks again cost \(1+o(1)\).

If a jump \(x\) is below \(\rho\), each of the remaining \(k\) jumps must be within \(O(x+h)\) of 1. Fix \(k-1\) of those and restrict the last to an \(O(h)\) interval, so their total intensity is at most \(O(h(x+h)^{k-1}L^{-k})\). Sum the small jump in dyadic bins from \(L^{-B}\) to \(\rho\): its total contribution divided by \(hL^{-k-1}\) is
\[
 O\bigl(\rho^{k-1}+h^{k-1}\log L\bigr).
\]
The second term tends to zero, and the first tends to zero with \(\rho\); this also proves finiteness of \(J_k\). The formula follows.

In particular around \(k\) there are **two distinct transition scales**: the cumulative excursion needs a simplex with \(k\) small deficits, whereas an interval sees a codimension-one slice and hence \(k-1\) powers of the deficit. Using the cumulative scale as a local-density bound would miss this distinction.
