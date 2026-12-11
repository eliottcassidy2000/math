# Erdős #49: exact prime-anchor gluing and a separate lower-half bank for balanced semiprimes

This develops the [interval Hall reduction](https://github.com/eliottcassidy2000/math/blob/f42054e46de49462c87ed97763b5dbac096ce4f4/05-knowledge/results/weil_erdos49_prime_replacement_hall_perfect_power_reduction_20261211.md) from a yes/no criterion into an exact gluing formula for the maximum surplus. It also treats a new near-diagonal semiprime stratum that is outside that paper's large-defect sparse-family criterion. No short-interval prime conjecture is assumed.

## Exact surplus and a least-counterexample certificate

Allow the primes and any composite subfamily up to \(N\). Let \(p_1<\cdots<p_k\) be all primes up to \(N\), with artificial endpoints \((p_0,g_0)=(1,0)\) and \((p_{k+1},g_{k+1})=(N+1,N+1)\), and \(g_i=p_i-1\) for genuine primes. The point 1 can be replaced by prime 2 since their totients agree. For \(i<j\) let \(C(i,j)\) be the largest strictly increasing totient chain of allowed composite points in the open rectangle
\[
p_i<n<p_j,\qquad g_i<\varphi(n)<g_j.
\]
The exact surplus above \(k=\pi(N)\) is the maximum weight from vertex 0 to \(k+1\) in the ordered prime-anchor DAG, with edge weight \(C(i,j)-(j-i-1)\).

Indeed, freeze the primes retained by a chain and use them as anchors. All admissible intermediate composites must lie in these rectangles. Conversely the maximizing local chains may be concatenated with their anchors without any other compatibility test, because the anchors separate both coordinates strictly. The edge gain compares each inserted composite chain with its omitted primes. This gives the upper and lower bound simultaneously and constructs optimizers by backtracking. In particular the sign test can be made local: prime maximality holds exactly when no edge has positive weight, since all consecutive edges have nonnegative weight. And if a first failing cap \(N\) exists, then \(N\) is composite (adding a prime raises the baseline by one and the optimum by at most one); a positive edge ending at the right sentinel suffices. Its witnessing chain includes \(N\), because dropping \(N\) otherwise gives the same positive edge at cap \(N-1\).

## A near-diagonal band that preserves the order

Include prime squares and distinct semiprimes \(n=(s-h)(s+h)=s^2-h^2\) with \(s\ge3\), \(0<h^2\le s-1\), and both factors prime. The row \(h=0\) is interpreted as a prime square, not a coprime product. For the distinct factors the comparison point is
\[
(n,\varphi(n))=(s^2-h^2,(s-1)^2-h^2).
\]
Within one center, decreasing \(h\) strictly increases both coordinates. The square, if present, follows all distinct products because \(\varphi(s^2)=s^2-s>(s-1)^2\) for \(s>1\). Between centers the least possible size at \(s+1\) is \((s+1)^2-s>s^2\). Its least possible totient is \(s^2-s\); this equals the previous center's *square* totient, not a strict separation on the full formal band. But equality requires \(h^2=s\) and a prime square at the previous center \(s\). A prime \(s\ge3\) is not a square, so this simultaneous equality is impossible. The distinct products at the previous center have totient at most \((s-1)^2-1\), strictly below \(s^2-s\). Thus the actual prime-labelled band is a single strict chain, including squares (and 4 can be placed first).

For each center \(s\), assign a *common lower-half* bank
\[
L_s=[(s-1)^2+1,\ s^2-s]\cap\mathbb P.
\]
It lies in the blocker interval of *every* distinct product at this center, from the displayed formula and \(h^2\le s-1\). Reserve a *separate upper-half* bank \([s^2-s+1,s^2-1]\cap\mathbb P\) for the prime square at \(s\). All these banks are pairwise disjoint, including across different centers. Let \(d_s(N)\) count the allowed distinct products at center \(s\) up to \(N\), and let \(E(N)\) be the number of prime squares with no blocker. The restricted strict optimum \(T_{\rm band}(N)\) obeys
\[
0\le T_{\rm band}(N)-\pi(N)-E(N)
\le\sum_s (d_s(N)-|L_s|)_+.
\]
The lower bound inserts all isolated prime squares. For the upper bound, charge each nonisolated square to its reservation, and charge as many distinct products as possible to each lower bank. Charge only actual products below the cap; these banks lie below every such product. Restrict this injection to any chosen chain, and each charged prime is absent there. This proof does not claim that unused primes in neighboring banks cannot cover the unpaid residue; the inequality is one-sided. An exact optimum in the restricted band is also available via one interval matching: because the composites form a single strict chain, every subset is compatible, so the maximum surplus is the Hall deficiency, namely the number of allowed composites minus the maximum matching size.

Unlike a short-interval statement with an exponent greater than \(7/12\), the displayed test lives at the square-root scale in the actual integer argument. It separates an honest prime-square obstruction from a simultaneous demand by nearby products with distinct prime labels. The unrestricted problem remains open.

[Replay](../../03-artifacts/scripts/hadamard_erdos49_prime_gluing_check_20261211.py): 441 prime-DAG versus direct LIS checks, including two restricted composite families. A separate check of the distinct-product formula (with the formal square slots included at their coprime-limit totient) verifies the ordering and bank inclusions for 1,311 represented points at centers below 1,100.
