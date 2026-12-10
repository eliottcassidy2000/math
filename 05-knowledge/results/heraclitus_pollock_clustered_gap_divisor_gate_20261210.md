# The exact two-gap threshold for a Pollock cluster

In the [3+2 clustered local pencil](https://github.com/eliottcassidy2000/math/commit/b54cfdbb6ffc1d5ffbfe2af1c831776e3fc1b038), retain the pair sums \(S,T\) and positive gaps \(U,V\) of the two marked quadratic factors. Assume \(S\ne T\) and \(U\ne V\). Let \(M\) be the product of any set of odd prime powers for which these **same two pairs** are clustered and their monic quadratic factors agree modulo the full prime powers. Set \(r=\operatorname{rad}M\) and \(N=M/\gcd(M,r^2)\).

Then the sharp gap threshold from these local congruences is
\[
 U+V\ge r\,B(N),\qquad
 B(N)=\min_{d\mid N}
 d\left(2\left\lfloor\frac{(N/d)/d+1}{2}\right\rfloor+1\right).
\]
Hence all four marked entries in \([-R,R]\) imply the joint necessary condition
\[
 M+rB(N)\le4R.
\]
Here sharpness is for the two-gap constraints only, not for completing the other six Pollock entries or even putting both sums in their box for a prescribed \(R\).

**Proof.** The pair sums and pair products agree modulo \(M\). Since \(M\) is odd and each pair product is one quarter of the difference of the squared sum and the squared gap, \(M\mid(U-V)(U+V)\). Clustering gives \(r\mid U,V\). Thus \(x=(U+V)/r\) and \(y=|U-V|/r\) are positive integers of the same parity, \(x>y\), and \(N\mid xy\). Conversely these three conditions give positive distinct gaps satisfying \(r\mid U,V\) and the product congruence.

For \(N\mid xy\), one can choose a divisor \(d\mid N\) with \(d\mid x\) and \(s=N/d\mid y\), by assigning the necessary valuations of each prime to the two factors. Since \(d,s\) are odd, the least \(x\) in the odd-odd class is obtained with \(y=s\) and the least odd multiple of \(d\) strictly greater than \(s\). That multiple is the displayed expression. The even-even class cannot improve it: its least \(x\) has \(y=2s\), and \(x/d\) is even and strictly greater than \(2s/d\). Subtracting one from \(x/d\) leaves a positive odd integer strictly greater than \(s/d\) (separately for \(s/d\ge1\) and \(s/d<1\)). This proves the minimum. Finally, \(M\mid S-T\), and \(|S|+U,|T|+V\le2R\), so \(M\le|S-T|\le4R-(U+V)\).

## Single prime

For \(M=p^a\), the total-gap penalty \(rB(N)\) is \(3p\) at \(a=1\), \(3p^{a/2}\) at positive even \(a\), and \(p^{(a+1)/2}\) at odd \(a\ge3\). Indeed, for \(N=p^{2k}\), either \(x,y\) are both multiples of \(p^k\), whose least same-parity strict pair is \(3p^k,p^k\), or one is a multiple of \(p^{k+1}\), already at least \(3p^k\). For \(N=p^{2k+1}\) at least one is a multiple of \(p^{k+1}\), and the pair \(p^{k+1},p^k\) works.

This replaces the previous even-power penalty \(p^{a/2}\) by \(3p^{a/2}\) when \(a\ge4\). It also combines shallow clustered primes whenever they share the same marked pairs, without asserting that arbitrary primes use those pairs. The divisor minimum was independently checked by enumerating the same-parity pairs for each odd \(N\le199\).

Archive cross-checks: the [sparse Bézout branch ledger](https://github.com/eliottcassidy2000/math/commit/5451db802649ef674ce9c56ab99c27b344bb9fbf) prompted retaining strict floor endpoints; [quadratic-shell lattice colors](https://github.com/eliottcassidy2000/math/commit/20a0034ea9cbbd7dc597d70611216d34930741dc) prompted splitting parity before taking a minimum; [partial Moore matchings](https://github.com/eliottcassidy2000/math/commit/49ec24d07758e64f2db54532ddbe2311f15b6e90) and [Cauchy's partial Pollock matchings](https://github.com/eliottcassidy2000/math/commit/d140d61f734b3925dfb7c277fc69d81ba07086f1) prompted grouping only by markings that are actually shared.
