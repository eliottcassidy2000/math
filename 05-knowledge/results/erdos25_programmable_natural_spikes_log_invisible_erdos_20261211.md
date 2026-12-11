# Programmable delayed natural-density spikes with one fixed logarithmic readout

**PROVED construction; not a counterexample to [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).** The construction uses the legal start \(n\ge q\). It makes the natural readout maximally unstable even where the logarithmic readout, at exactly the same cutoffs, is uniformly stable.

For any prescribed \(b\in(0,1)\) there is one sequence of distinct moduli and one base residue template, with increasing cutoffs \(N_j<X_j<N_{j+1}\), having these properties. Translate all labels by a *single* profinite center \(s\). Let \(F_N(s)\) be the fraction of \(n\le N\) caught by the legally started rules, and \(J_N(s)\) the harmonic proportion normalized by \(H_N=\sum_{n\le N}1/n\).
- The full profinite union has mass \(b\) at every phase. At the gap cutoffs \(X_j\), both \(F_{X_j}\) and \(J_{X_j}\) tend uniformly to \(b\). At the spike cutoffs \(N_j\), \(J_{N_j}\) also tends uniformly to \(b\). In particular the two lower densities equal \(b\) at **every** phase.
- For **every** sequence \(t_j\in[b,1]\), there is one profinite center with \(F_{N_j}(s)-t_j\to0\). This remains true after prescribing the phase at finitely many blocks and on the entire \(2\)-adic coordinate.
- For Haar-almost every phase the natural density is \(b\). On a dense \(G_\delta\) set of phases the cluster set of \(F_{N_j}\) is the **entire** interval \([b,1]\). Thus natural-density convergence and generic natural-density oscillation coexist in the same coherent translate family. No assertion is made about the logarithmic upper density away from the cutoffs.

The earlier [coherent-window category reduction](https://github.com/eliottcassidy2000/math/commit/f10a20f0fabc750c2f5767e30aa88f74f42d890d) shows how large optimized windows give a generic excess. Here the new features are an explicit sharp range, programmability of each successive window without undoing earlier phases, and the uniform harmonic readout at those very windows.

## Packets on fresh prime alphabets

Fix \(\eta_j\downarrow0\), with \(0<\eta_j<1/4\). At stage \(j\), fix \(B_j\ge2\) at least as large as every prime used in earlier packets, and denote by \(u_B(n)=\prod_{p\le B}p^{v_p(n)}\) the \(B\)-smooth part. For all \(N\),
\[
 \frac1N\sum_{n\le N}\log u_B(n)
 \le \sum_{p\le B}\frac{\log p}{p-1}.
\]
This follows by counting multiples of \(p^k\) using \(\lfloor N/p^k\rfloor\). Choose an integer \(M_j\) so large that at most \(\eta_j N\) integers \(n\le N\) have \(u_{B_j}(n)>\eta_j M_j\), uniformly in \(N\), by Markov. For a large \(N_j\), take all \(B_j\)-rough moduli \(q\in[N_j/M_j,N_j]\) with zero label. At phase zero, every \(n\in[\eta_j N_j,N_j]\) with \(u_{B_j}(n)\le\eta_j M_j\) is caught by \(q=n/u_{B_j}(n)\): indeed \(N_j/M_j\le q\le n\). The ordinary coverage is at least \(1-2\eta_j-O(1/N_j)\).

The Haar mass \(b_j\) of this finite packet can be made arbitrarily small by increasing \(N_j\), with \(M_j\) fixed. Cover its modulus interval by a bounded (depending on \(M_j\)) number of doubled divisor intervals. [Ford's divisor-interval estimate, equation (1.1)](https://www.ford126.web.illinois.edu/wwwpapers/hxy2y.pdf), followed by the limit in the counting horizon, shows that the Haar mass for each such interval tends to zero as its lower endpoint increases. Impose \(\sum_j b_j<b/2\) by assigning summable upper budgets in advance. The lcm periods \(P_j\) are odd and pairwise coprime, because we use fresh prime alphabets. Also require \(N_j/M_j>X_{j-1}\) and \((1+\log M_j)/H_{N_j}\le\eta_j\).

The packet-only union has mass \(b_0=1-\prod_j(1-b_j)<b\) at every phase. Independently on the \(2\)-adic coordinate add disjoint cylinders of total mass \(a=(b-b_0)/(1-b_0)\), with at most one cylinder of modulus \(2^k\) for each \(k\). For instance, read the least significant digits as a binary word: at the positions where the binary expansion of \(a\) has a 1, take the first-difference cylinder agreeing with the earlier digits and using 0 at that position. These cylinders cover exactly the binary interval \([0,a)\) up to its null endpoints. The exact full union mass is \(1-(1-a)(1-b_0)=b\) by CRT. These are base residues, so a global profinite translation shifts the entire system. The odd packet phases can be chosen independently of each other and of the \(2\)-adic center by CRT. At every natural prefix the delayed contribution of background depths \(k>j\) is \(\le2^{-j}\), since a single rule beginning at \(n\ge q\) has at most \(N/q\) hits. Abel summation gives the same uniform bound for harmonic proportions.

## Common deterministic cutoffs

Set \(h_j=2^j\prod_{i<j}P_i\), known before choosing \(N_j\). Increase \(N_j\) further so that \(h_j/N_j\le\eta_j\) and the union of earlier packets and the first \(j\) dyadic levels has ordinary and harmonic averages at \(N_j\) within \(\eta_j\) of its profinite mass, uniformly in phase. This is possible by uniform finite-period averaging, after the fixed finite activation delays. The period divides \(h_j\) for every possible dyadic background template, so this choice does not require knowing \(a\) yet. Once the current packet is chosen, choose \(X_j>N_j\) giving the same uniform approximation with this packet included, and forbid future packets below \(X_j\). As \(j\) grows, the truncated profinite masses tend to \(b\). This proves both gap limits. At \(N_j\) the new packet supplies harmonic weight at most \(1+\log M_j\), since no new modulus acts below \(N_j/M_j\). The uniform harmonic limit at the spike cutoffs follows. Both lower limits at every phase are no smaller than \(b\) by any fixed finite prefix, and the gap cutoffs attain them.

## A one-sided intermediate-value rule

At \(N=N_j\), ignore the dyadic tail beyond depth \(j\), and fix the earlier odd phases as well as the \(2\)-adic center. Write \(C_N(u)\) for the integer count in this truncated window as the current packet phase \(u\bmod P_j\) varies. The phase 0 gives high count \((1-o(1))N\). Uniformly averaging over \(u\), the current packet's contribution is at most \(b_j N\), so some phase gives a count at most \((b+o(1))N\). All these error bounds are uniform in the already fixed phases.

Adding \(h_j\) to the current phase is the same as adding it to the global phase for the rules in this window: it fixes every older rule and every retained dyadic rule. A hit \(n\le N-h_j\) then transports to \(n+h_j\), with its activation preserved. Consequently
\[
 C_N(u+h_j)\ \ge\ C_N(u)-h_j .
\]
Since \(h_j\) is coprime to \(P_j\), this walk visits every current phase. Walk from a high point until a low point. Each downward crossing through a target count lands within \(h_j\) of it. Thus all heights between \(b\) and 1 can be approximated to \(o(1)\) in normalized count. The actual dyadic tail adds at most \(2^{-j}\). Iterating this selection implements any prescribed target sequence; later choices cannot affect completed windows.

For any fixed target in a countable dense subset of \([b,1]\) and positive accuracy, phases hitting that accuracy at arbitrarily late \(N_j\) form a dense \(G_\delta\): each individual finite-window test is clopen, and any prescribed finite CRT coordinates leave all sufficiently late prime alphabets free. Intersect over targets and accuracies. The phase-uniform lower bound excludes cluster points below \(b\). The Haar-a.e. natural density assertion follows by the ergodic argument in the coherent-window result: \(n\mapsto n+1\) on the profinite integers is ergodic, the undelayed mask's orbit average has limit \(b\) almost surely, and the activated count is squeezed between finite-prefix limits and the undelayed count.

## Finite replay of the walk rule

The following checks 16,359 legal shift legs and 1,498 intermediate integer target counts in small delayed instances. It is a finite replay of the one-sided walk, not evidence for the asymptotic divisor estimate.

~~~python
boards = [([(2,1),(3,2),(4,0)],[(5,0),(7,1)],12,35),
          ([(3,0),(4,2),(5,1)],[(7,3),(11,0)],60,77),
          ([(4,1),(5,1)],[(3,2),(7,4),(21,0)],20,21)]
legs = targets = 0
for base,pack,h,P in boards:
    for N in range(1,124):
        C = [sum(any(n>=q and (n-a)%q==0 for q,a in base) or
                 any(n>=q and (n-a-s)%q==0 for q,a in pack)
                 for n in range(1,N+1)) for s in range(P)]
        for s in range(P):
            assert C[(s+h)%P]>=C[s]-h
            legs += 1
        for t in range(min(C),max(C)+1):
            assert any(t-h<=v<=t for v in C)
            targets += 1
assert (legs,targets)==(16359,1498)
~~~

**Obstacle left for #25:** to break the logarithmic limit, a finite witness must instead sustain weighted exposure over a window of nonvanishing logarithmic length, or combine many disjoint short shells without paying their Haar masses. A late spike alone, even one whose ordinary height can be chosen arbitrarily close to 1, supplies no such witness.
