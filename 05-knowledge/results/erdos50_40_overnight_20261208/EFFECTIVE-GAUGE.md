# Erdős #40: a computable gauge from finite certificates

This records the effective version of the compactness reduction for the [existence half of #40](https://raw.githubusercontent.com/google-deepmind/formal-conjectures/main/FormalConjectures/ErdosProblems/40.lean). It gives a specific finite-certificate stream, not a claim that the stream always produces its next certificate. Write \(A(n)=|A\cap[1,n]|\) and \(B_2[g]\) for unordered representation cap \(g\).

For \(j\ge1\), let \(H_j\) be the first \(L\ge j\) for which no \(B_2[j]\) subset \(A\subset[1,L]\) satisfies
\[
 j^2 A(n)^2\ge n\quad (j\le n\le L).
\]
All these are finite decisions involving just integer counts. A stage may fail to terminate. A finite search can branch on inclusion at each integer; monotonicity lets it stop at the first violated cap or threshold.

**Effective equivalence.** The following statements are equivalent:
1. No bounded-cap sequence has \(A(n)\gg\sqrt n\) eventually (the strong/general Erdős–Turán statement).
2. Every \(H_j\) is finite.
3. Some positive gauge \(G(n)\to\infty\) works in #40.
4. Some total computable, nondecreasing, positive integer gauge \(G(n)\to\infty\) works in #40.

Indeed, the finite bitstrings for stage \(j\) form a finitely branching prefix tree with an infinite path exactly when \(H_j\) is infinite. An infinite bounded-cap witness with eventual \(A(n)\ge c\sqrt n\) gives an infinite path for some \(j\ge\max(g,1/c,\text{start})\), and an infinite path conversely gives such a witness. A square-root witness trivially defeats every divergent gauge. To produce the actual gauge when all stages finish, let
\[
 K_j=\max(H_j,j,1+K_{j-1}),\quad K_0=0,\qquad
 G(n)=\max(1,\lfloor\sqrt j\rfloor)\quad\text{if }K_{j-1}<n\le K_j .
\]
For a fixed capped \(A\) and every sufficiently large \(j\), failure of the finite test supplies some \(n_j\in[j,H_j]\) with \(A(n_j)<\sqrt{n_j}/j\). As \(n_j\le K_j\), \(G(n_j)\le\sqrt j\), so \(A(n_j)G(n_j)/\sqrt{n_j}<1/\sqrt j\). This proves the desired implication and gives a single algorithm for the gauge, conditional on termination of its finite searches. Ordered versus unordered off-diagonal conventions make no difference to boundedness; finitely many early sums also cannot change it.

**One canonical finite target instead of two density parameters.** Let \(\psi(b)\) be the least possible maximum sum-**unordered** cap among \(b\)-element sequences \(a_1<\cdots<a_b\) satisfying \(a_i\le i^2\), as in [Grekos, Haddad, Helou, and Pihko](https://onlinelibrary.wiley.com/doi/10.1155/2014/826141). Their paper counts ordered pairs; for that convention the sufficient threshold below is \(12j^3\). If the unordered \(\psi(b)>10j^3\), then
\[
 H_j\le \max\!\left(j,\left\lceil\frac{b^2}{2j^2}\right\rceil\right).
\]
Here is a reduction with explicit cap accounting. Suppose a candidate \(A\) survived through the right-hand side \(L\); set \(M=2j^2\), replace each \(a\) by \([M(a-1)+1,Ma]\), and add \([1,Mj]\). For each sum, at most two possible old sums \(a+a'\) contribute, each with at most \(2j\) ordered old pairs and at most \(M\) pairs of offsets. Adding the initial interval costs at most \(Mj\) extra unordered representations of a fixed sum, since a new point determines its partner. Thus the enlarged unordered cap is at most \(5Mj=10j^3\). For the ordered cap, the offset estimate gives \(4Mj\) before the initial interval and insertion costs at most \(2Mj\), giving \(12j^3\). For \(x\le Mj\) the interval provides at least \(\sqrt x\) points. For \(Mj<x\le b^2\), use \(n=\lfloor x/M\rfloor\in[j,L]\); the count is at least \(M\sqrt n/j\ge\sqrt x\). So its first \(b\) points satisfy the canonical bounds and contradict \(\psi(b)>10j^3\).

Neither the [correlated splice](POLYNOMIAL-SPLICE.md) nor a finite list of successful certificate stages proves their universal termination. This separates an effectively enumerable proof obligation from a usable explicit gauge such as a power of a logarithm, for which quantitative certificate heights would still be required.
