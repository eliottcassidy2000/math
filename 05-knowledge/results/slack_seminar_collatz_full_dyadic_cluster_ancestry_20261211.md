# All ancestry bits on the same Collatz insertion cluster

December 11, 2026. Build on the [unit-stride repair](hadamard_collatz_one_short_all_consecutive_positions_20261211.md), the [cluster-entry proof](slack_seminar_collatz_adjacent_insertion_extremal_index_20261211.md), and [Euler's one-bit cluster law](https://app.slack.com/archives/C0CR5PHT4LR/p1796952125775589). A complete lift at every fixed precision can be read from one exit digit sequence; there are not independent bits attached to the different sites in a cluster.

Use the original normalized unlifted coefficient \(X_j=e_j/M_j\) on the unit-stride scan. Write \(a=A^2=2^{180}\), \(b=B^2\), \(\theta=1-1/a\). Work in Haar long-count phase in one fixed odd phase class. For each fixed \(h\), let \(e_j^{(h)}\) be the least positive lift to modulus \(2^h M_j\) with the same endpoint residue conditions on the same phase. They define one compatible \(Q_j\in\mathbb Z_2\) by
\[
                       e_j^{(h)}=e_j+M_j[Q_j]_{2^h}.
\]
This marks the ordinary least coefficient. Its lift costs nothing precisely when \(Q_j=0\bmod 2^h\); depth one is the physical odd-start test. At thresholds \(O(1/J)\) in the *unlifted* scaling, the lift itself can hit only if it costs nothing.

## Exact transport

Let \(v=z/J\) with fixed \(z>0\). If \(X_j\le v\), then for large \(J\) we have \(bX_j<1\) and \(e_{j+1}=b e_j+D_j M_j\) with \(D_j\in[0,a-1]\). The higher-modulus congruence holds by the same CRT argument as at depth zero, and gives, in \(\mathbb Z_2\),
\[
                   bQ_j=D_j+aQ_{j+1}.
\]
The next site hits exactly when \(D_j=0\). Each \(D_j\), when read after the coefficient through site \(j\), is uniform over those \(a\) choices. After the first nonzero digit, the residue of \(Q_{j+1}\) at every fixed precision is uniform from the unused phase bits, independent of what was read so far. Hence \(Q_{\rm exit}\), the mark of the *last hitting site*, is Haar on \(\mathbb Z_2\setminus a\mathbb Z_2\). It is independent of the cluster length and entrance height. Conditional on the exit mark and the cluster length \(L\), the marks at distances \(d=0,\ldots,L-1\) from the last site are exactly
\[
                    Q_{\rm exit}(a/b)^d .
\]
In particular their valuations rise by 180 for each step backwards. The exit valuation \(W\) has law
\[
            \Pr(W=w)=2^{-w-1}/(1-2^{-180}),\quad 0\le w<180.
\]
All depths are coupled by the single \(W\) and the deterministic staircase \(W+180d\).

## Marked Poisson law

As \(J\to\infty\), keep time measured in units of the scan length and heights in units of \(v\), marking each hit by its reading \(Q_j\). Cluster starts converge to homogeneous Poisson points on \([0,1]\) with intensity \(\theta z\). Each cluster has independent marks:
- \(U\), entrance height, with CDF \(F(t)=(t-a^{-1}\min(1,at/b))/\theta\) on \([0,1]\);
- \(L\) geometric on the positive integers with stop probability \(\theta\);
- \(Q\) Haar on \(\mathbb Z_2\setminus a\mathbb Z_2\).

At each Poisson time the list of marked points is
\[
       ((b/a)^i U,\ (a/b)^{L-1-i}Q), \qquad i=0,\ldots,L-1.
\]
The entrance-height expression subtracts continued hits: a prior hit is carried to a height at most \(tv\) exactly when its height was at most \(v\min(1,at/b)\) and the new digit was zero. The geometric length and exit distribution use only future digits. For a proof of process convergence, truncate length at a fixed \(L_0\) and record marks modulo any fixed \(2^h\). These use at most \(L_0+1+\lceil h/180\rceil\) further positions. Use the cluster-entry blocks, dropping that many sites at each right edge. Their total hit probability tends to zero. Conditional block probabilities for any fixed entrance interval, length and residue cylinder admit the same entry estimate uniformly before the preceding gap, and the probability of two starts summed over blocks is \(o(1)\). Multiplying block Laplace transforms (also for any finite set of time intervals) gives the asserted independent Poisson marks. Let \(L_0\to\infty\) using the geometric tail; finite dyadic cylinders determine the law on the compact mark space. The terminal phase modulus for fixed \(h\) increases by only a constant factor, so the same laws hold for ordinary long counts \(r\le R\) in the controlled tests of the unit-stride scan.

For example, in each cluster the number of hits retained at depth \(h\) is exactly
\[
              (L-\max(0,\lceil(h-W)/180\rceil))_+ .
\]
For the common threshold \(z/J\) at any fixed depth, the probability that a cluster is retained is \(2^{-h}\): equivalently \(W+180(L-1)\) has geometric valuation tail \(2^{-h}\). Thus the single-depth no-hit limit is \(\exp(-\theta z\,2^{-h})\), though the depth-by-depth counts are far from independent. For different thresholds use the same ordered list of heights and marks and take the Poisson no-hit probability for their union. This is a statistical law for a controlled family of finite fork insertions, not a proof of Collatz.

## Different lengths: full marked independence and a doubled separation range

[Hadamard's joint minima theorem](hadamard_collatz_insertion_lengths_joint_extreme_law_20261211.md) excludes close hits of different lengths by comparing the exact cross-coefficient congruence modulo \(A-B\). There is a second independent check: reduce its forced equality
\[
 U_h e_{j+s,h'}= B^{2s}U_{h'}e_{j,h}
\]
modulo \(A+B\), where \(A/B=-1\) and \(U_h=\sum_{i<h}(A/B)^i\) reads the parity of \(h\). The odd phases again satisfy \(e_{j+s,h'}\equiv B^{2s}e_{j,h}\), and the common coefficient is a unit modulo \(A+B\). The last assertion is an exact Euclidean computation from the one-short note:
\[
 \gcd\left(( (A^2-B^2)\,11442035
       -5064803067389818908286079719491245657566277740295541179 )/3^{15},
       A+B\right)=1.
\]
Thus a necessary condition for close cross-length hits, at every fixed repair precision, is \(h\equiv h'\bmod 2(A-B)\), not just modulo \(A-B\). This is a necessary condition, not a construction of a resonance.

The marked-process argument now works jointly across any fixed menu of diameter less than \(2(A-B)\). At each length the same exact recurrence and dyadic staircase hold, with its own binary starting depth and normalized threshold. Revealing all lengths and their fixed truncated marks costs only a fixed number of extra phase digits compared to revealing one. In the common blocks, cross-length close hits are excluded by the doubled congruence, and long-range conditional mesh errors are \(O_{\rm menu,h}(a^{-s})\) at gap \(s\), just as for minima. The block Laplace transform therefore multiplies to that of *independent marked Poisson cluster processes*, with the list law above at each length. For the common ratio threshold and the first \(H=2(A-B)\) lengths, the error bound for adding the remaining lengths is consequently of order \(A^{-2(A-B)}\) rather than \(A^{-(A-B)}\), using Hadamard's same one-point tail bound.

## The first real resonance transmits a fixed number of bits

[Euler's first-resonance calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796952243649599) constructs same-position joint rare hits for lengths \(1\) and \(1+d\), \(d=2(A-B)\). For these hits \(e_1=Pw,\ e_{1+d}=Qw\) with the odd integers \(P=B^d,\ Q=(A^{1+d}-B^{1+d})/(A-B)\). Write their complete ancestry marks \(Z_1,Z_{1+d}\) (called \(Q_j\) above for a fixed length) on the same phase. The underlying binary endpoint equations, lifted through every power of 2, give the equality
\[
  e_1+M_1Z_1=\frac{P}{Q}\big(e_{1+d}+M_{1+d}Z_{1+d}\big)
  \quad\text{in }\mathbb Z_2.
\]
Indeed the exact \(2\)-adic binary readings differ by the ratio \(P/Q\) of the geometric-sum factors, with the same \(B^{2k}\) term at a common position. Subtract the equality between the ordinary coefficients and use \(M_{1+d}/M_1=A^d\) to get
\[
                      Z_1=(P/Q) A^d Z_{1+d}.
\]
This is stronger than independence failing: the long block's mark determines the one-short mark and shifts its valuation by exactly \(90d\). Given a deep same-position shared event, \(Z_{1+d}\) is Haar, since the event uses only digits through the ordinary deepest coefficient. Thus the short block automatically passes its first \(90d\) ancestry bits, with an independent geometric valuation tail thereafter. Equivalently its hit continues for the next \(d/2\) insertion positions with certainty even if the long block exits immediately. The further continuation count is exactly the long block's further continuation count, by repeatedly applying \(bZ=D+aZ_{\rm next}\). So the first resonance locks the two *remaining* cluster lifetimes with a deterministic delay \(d/2\), on the ordinary thresholds at that simultaneous hit. This does not classify higher resonances or the joint entrance law of the two processes.