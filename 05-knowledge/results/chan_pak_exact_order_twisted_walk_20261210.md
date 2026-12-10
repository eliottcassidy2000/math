# Exact tournament order from an inventory-twisted congruence walk

**Proved.** There is an absolute constant \(C\) such that for every odd \(M>1\), every residue \(r\bmod M\), and **every integer vertex order** \(N\ge C\log(2M)\), a strong tournament on exactly \(N\) vertices has Hamilton count \(r\bmod M\). It is a literal interleaved word, using only the transitive three- and four-vertex suffixes, and has count at most \(\exp(O(N))\). This strengthens [exact even word-length mixing](hadamard_interleaved_all_odd_moduli_20261210.md): the two letters cost different numbers of vertices, so word length alone does not supply all orders. It is not an exact integer count result or a dyadic theorem.

## 1. Use a phase to keep the letter inventory

Use the two transitive interleaved maps \(X=\left(\begin{smallmatrix}1&2\\16&16\end{smallmatrix}\right)\), \(Y=\left(\begin{smallmatrix}1&2\\32&32\end{smallmatrix}\right)\), costing five and six vertices. Start at \((1,4)\) and finish with the singleton strong completion \(D+U\). A word of length \(n\) and \(Y\)-inventory \(k\) has exactly \(5n+k+4\) vertices.

The fixed signed shears \(L(6),U(12),XU(192)X^{-1}\) from the all-odd mixing proof have not only net total exponent zero, but **zero exponent of each letter separately**. Indeed the two shear identities are balanced separately in their intermediate generators \(A,D\), hence also in the original letters \(X,Y\); the extra conjugation is balanced. That proof gives a uniform Bourgain–Varjú gap on the functions with zero mean in every nonzero mod-3 fiber (or on all mean-zero functions if \(3\nmid M\)). Both letters preserve this subspace, since they permute the equal-sized fibers.

For an angle \(\theta\), use the twisted operator
\[
                               P_\theta=\tfrac12(U_X+e^{i\theta}U_Y).
\]
Then \([e^{ik\theta}]P_\theta^n\), in the sense of Fourier extraction, is precisely the unnormalized kernel taking only words with \(k\) letters \(Y\). We claim exponential contraction of the centered subspace **uniformly in \(\theta\)**. Use the [same fixed-length positive comparisons](hadamard_interleaved_exact_length_logarithmic_mixing_20261210.md) as before, writing a balanced shear as a word in finitely many \(C_i=X^{-i}(X^{-1}Y)X^i\) and their inverses after one common conjugation. The exponent sum in the \(C_i\) for each signed shear is zero, since each \(C_i\) has \(Y\)-exponent one.

Each \(C_i=P_i^{-1}Q_i\) is a ratio of two positive words of the same fixed length \(L\), with inventories differing by one; common left padding in \(X\) does not change that difference. The Hilbert variance identity for the average \(P_\theta^L\) of the unitary vectors \(e^{i\theta k(w)}U_w f\) therefore controls
\[
                        \|(e^{i\theta}U_{C_i}-I)f\|^2
               \ll \|f\|^2-\|P_\theta^L f\|^2,
\]
with an absolute constant depending only on the fixed comparisons. The inverse has the same displacement norm. Telescoping a shear uses only a bounded number of such estimates; its phase cancels because its net \(Y\)-exponent is zero. The uniform shear gap now gives \(\|P_\theta^L f\|^2\le(1-\epsilon)\|f\|^2\), with \(\epsilon>0\) independent of \(M,\theta\). The usual equal-length proof is the special case \(\theta=0\). Fourier inversion over \(\theta\) gives the same absolute exponentially small error for every inventory coefficient; there is no need for a relative small-denominator estimate in the twist.

## 2. The finite rail also accepts a fixed inventory

For even \(n\), the mod-3 state from the initial pair is off the axes. Among the six-letter tails having exactly three \(Y\)'s, **each** off-axis input reaches all four off-axis outputs. The [finite replay](../../04-computation/experiments/chan_pak_exact_order_twisted_walk_20261210.js) checks all 20 tails for each input. Thus for even \(n\) and \(|k-n/2|\le5\), the unconditional probability of any given off-axis output *and* inventory \(k\) is at least
\[
             2^{-6}\Pr\{\operatorname{Bin}(n-6,1/2)=k-3\}\gg 1/n.
\]
Indeed any prefix with the required inventory has at least one eligible tail to that output, and a bounded displacement from the central binomial atom has a uniform lower bound proportional to \(1/n\) (use its maximum and adjacent ratios). If \(3\nmid M\), the plain binomial lower bound is enough.

Projection onto constant functions in the appropriate fiber gives each lift of the target base pair at least \(c/(nM^2)\) in the inventory coefficient. The centered error is \(O(\exp(-c'n))\) by section 1, so every such lift is attained as soon as \(n\ge C_0\log(2M)\). On the mod-3 off-axis rail the scalar \(D+U\) reads every residue. Choose a base pair for the desired digit, lift the scalar using \(D\), and on the prime-to-3 part choose primitive pair \((r-1,1)\). CRT gives a primitive target in the desired fiber.

## 3. All large vertex orders, not just one congruence class

For an arbitrary order \(N\), take an integer \(j\) nearest to \((N-4)/11\), put \(n=2j\), and \(k=N-4-5n\). Then \(k=n/2+s\) with \(|s|\le5\), and \(0\le k\le n\) for large \(N\). The preceding result gives every residue at that *exact* inventory and hence at order \(N\). The pair row sums grow by at most a fixed factor per letter, giving the height statement. The replay additionally checks all eleven central inventories at length 26 for \(M=9,15,25,35\), and validates the order conversion over 9,901 consecutive orders.

The counterexample to forgetting the sidecar is immediate: odd word lengths have only the axes rail at 3, and different inventories at the same even word length have different physical orders. This is the [S240 distinction between an arithmetic projection and a physical action](../../00-navigation/S240.md) in a weighted setting. The [S228 same-sidecar families](../../00-navigation/S228.md) suggested seeking one fixed order with many different targets, while [S252's marked transfer algebra](../../00-navigation/S252.md) suggests keeping the extra coordinate rather than fitting a scalar recurrence. Here the additional coordinate is the \(Y\)-inventory; the twist retains it without making the physical walk run backward.
