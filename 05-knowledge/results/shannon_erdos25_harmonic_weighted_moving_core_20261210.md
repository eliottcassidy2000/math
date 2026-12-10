# Erdős #25: charge a moving core for size and reciprocal mass separately

December 10, 2026. This extends [Erdős's moving exceptional-core theorem](erdos25_bounded_distinct_outside_primes_erdos_20261210.md), not the unrestricted conjecture. The bounded first-power count with a fixed exceptional set is already covered by the squarefull-kernel result cited there.

Let the moduli be distinct, each specifying a single residue class whose hits are activated only at integers strictly larger than its modulus. Fix \(k\ge1\). For sufficiently large \(X\), choose any set \(E=E_X\) of exceptional primes such that every active modulus \(n_i\le X\) has at most \(k\) exponent-one primes outside \(E\). Put
\[
L=\log X,\quad M=\log L,\quad y=M^{k+3},\quad W=M^{k+4},\quad
B=\sum_{p\in E}\log p,\qquad
H=\prod_{p\in E\cup\{p\le y\}}(1-1/p)^{-1}.
\]
**Theorem.** If \(BH M^{k-1}=o(L)\), the union has natural density, equal to its unactivated Haar mass. In particular if the exceptional primes have uniformly bounded reciprocal mass, it suffices that
\[
B=o\!\left(\frac{\log X}{(\log\log X)^{k-1}\log\log\log X}\right).
\]
The sharper conditional-chart cutoff with constant \(2^k\) still holds.

### Proof

Since \(B=o(L)\), the Euler product \(H\ll M\) as in the previous moving-core argument: the primes \(\le L^2\) contribute \(O(M)\), and there are \(O(L)\) remaining exceptional primes, each \(>L^2\). For \(S=E\cup\{p\le y\}\), use a core modulus \(Q=\prod_{p\in S}p^{e_p}\), with exponent \(e_p=\max(1,\lceil2\log W/\log p\rceil)\) if \(p\le W\) and one otherwise. Then \(\log Q\le B+O(W\log W)\). Every fixed prefix lcm eventually divides \(Q\). If \(R=\log Q+2\log L\), we have \(RH M^{k-1}=o(L)\) and \(R=o(L)\). Shorten the full moduli to \(N=Xe^{-2R}\).

Write each active modulus \(n=dq\), with full core part \(d\) and outside part \(q\); split the latter into an exponent-one squarefree part with at most \(k\) primes, and a powerful part. The sum of reciprocals of all the possible outside parts up to \(X\) is \(O_k(M^k)\), by the truncated prime reciprocal sum and the convergent reciprocal series of powerful integers. The nonsquarefree outside parts cost \(O_k(HM^k/y)=o(1)\) in reciprocals of full moduli, because their powerful part uses only primes \(>y\) and has reciprocal mass \(O(1/y)\). The core parts not dividing \(Q\) cost \(O_k(HM^k/W)=o(1)\), by multiplying the full core Euler product by \(\sum_{p\in S}p^{-e_p-1}=O(1/W)\). The remaining late rules \(n>N\) have squarefree \(q\) in \([N/Q,X]\); there are \(O_k(u(\log\log u)^{k-1}/\log u+\sqrt{u})\) possibilities up to \(u\), by selecting a largest prime above \(u^{1/(2k)}\) for numbers exceeding \(\sqrt u\). Dyadic summation gives reciprocal mass \(O_k((1+R)M^{k-1}/L+(1+R)/\sqrt{N/Q})\) for these \(q\). Multiplying by the **actual** factor \(H\) still gives \(o(1)\). Distinct full moduli allow these positive reciprocal sums to bound all deleted rules. Delayed activation makes each rule's actual count at most \(X/n\).

For the surviving rules work modulo \(Q\). On each chart the reduced moduli are squarefree of rank \(\le k\) and at most \(N=o(X/Q)\). For a finite chart interval of length \(T\), assign each hit to one reduced cylinder \(C_i\) of modulus \(q_i\), and let its assigned fraction be \(c_i\). Put \(Z=\sum q_i c_i 1_{C_i}\). Gcd's divisor-totient expansion and grouping assigned points by the divisor and their residue give
\(\mathbb E Z^2\le (1+N/T) 2^k\sum_i c_i\): a group with divisor \(h\) contains at most \(T/h+1\) assigned points, and \(\sum_{h\mid q_i}\varphi(h)/h=\prod_{p\mid q_i}(2-1/p)\). Cauchy–Schwarz gives chart hit fraction at most \((1+N/T)2^k\) times chart Haar mass. This works even if one ignores activation inside charts. Isolate any fixed prefix on the charts that it completely covers. The resulting upper bound is \(\mu(U_J)+2^k\mu(U\setminus U_J)+o(1)\), where \(U_J\) is the unactivated finite prefix. Let \(J\) tend to infinity; finite-prefix periodicity gives the matching lower bound. Without subtracting the prefix we get the stated uniform cutoff.

### A genuinely larger range, with divergent reciprocals

Take very rapidly growing \(L_j\). Choose a squarefree product \(D_j\) of primes from \([L_j,2L_j]\) with
\[
\log D_j\asymp L_j/\sqrt{\log L_j\,\log\log L_j}.
\]
There are enough primes by the prime number theorem. Pick \(L_j\) so that their reciprocal contribution is at most \(2^{-j}\), all these prime ranges are disjoint, and earlier core costs are \(o(\log D_j)\). Use the block of moduli \(D_j q\) for primes \(q\in[A_j,B_j]\), with \(A_j=\lceil e^{L_j}/D_j\rceil\). Choose a finite \(B_j\) giving total reciprocal sum at least one for the block, possible by divergence of prime reciprocals. Take the next \(L_j\) large enough to separate all new primes and new moduli from earlier blocks. All moduli are distinct, even though their summed reciprocal mass diverges.

At a cutoff with latest active block \(j\), use the union of the core prime factors through block \(j\). This leaves at most one exponent-one prime outside, with uniformly bounded core reciprocal mass and \(B=o(\log X/\log\log\log X)\), since \(\log X\ge L_j\). Thus the new theorem applies. In contrast, at the first modulus of block \(j\) the log cutoff is \(L_j+O(1)\) by Bertrand's postulate. Every core leaving any fixed number \(k\ge1\) of outside exponent-one primes must carry all but \(k\) factors of \(D_j\); its log budget is therefore \(\gg L_j/\sqrt{\log L_j\,\log\log L_j}\) and is not \(o(L_j/(\log L_j)^k)\). If \(k=0\) it must also carry the terminal \(q\), costing \(\sim L_j\), again outside the older condition. The comparison is with the earlier moving-core hypothesis, not a claim that no other known density theorem covers this family.
