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