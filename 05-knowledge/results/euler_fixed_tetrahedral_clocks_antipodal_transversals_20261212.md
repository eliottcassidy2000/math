# The full fixed-tag clock is an antipodal transversal on the 15-grid

[Shannon's fixed-tag criterion](https://github.com/eliottcassidy2000/math/commit/cd3b3b1d2c96987e203e3daf3aaac4e06be36269) determines when cutoff-eight tetrahedral slope 30 is attainable and the shortest clock. The actual arrangements admit an exact description too. **For each accepted layer orientation, normalize so a center is at zero. Modulo \(30d\) the optimal start patterns are precisely the subsets that choose one from each of the d pairs**
\[
\{15q,\,15(q+d)\},\qquad q=0,\ldots,d-1,
\]
**and choose zero from its pair.** Here \(d\) is the smallest number of layers moved by the primitive tag kernel. Thus the short tags reindex the d binary choices, but do not constrain them further. This concerns the sharp stacks, including every periodic optimum in that orientation.

## From the layer formula to complementary integer starts

Use Shannon's coordinates \(U=y-z,V=x-2z,W=z\). Write the tag as \(aV+bU+CW\), \(g=\gcd(a,C)=5d\), and \(A=a/g\). The accepted orientation has \(6\mid C/g\), \(\gcd(A,6)=1\), \(\gcd(b,d)=1\), and
\[
-b A^{-1}\equiv2d\pmod3.
\]
Within layer j, the congruence \(V=s_j\bmod6\) and arbitrary W place the starts exactly at
\[
5bj+a s_j\bmod \gcd(6a,C)=5bj+a s_j\bmod30d.
\]
Normalize \(s_0=0\) and write \(s_j=2j+3\eta_j\bmod6\), where \(\eta_j\) records parity of the preceding 5-slips. Dividing the starts by five gives
\[
u_j\equiv(b+2dA)j+3dA\eta_j\pmod{6d}.
\]
Since \(3\mid b+2dA\) and \(\gcd(b,d)=1\), also \(3\nmid d\) and \((b+2dA)/3\) is a unit modulo d. Thus modulo \(3d\) the j's exhaust the multiples of three. Because A is odd, each \(\eta_j\) chooses between the two lifts separated by \(3d\). The first parity is zero and the intermediate d−1 parities may be specified arbitrarily; the last slip in the d-cycle is then determined by the required total parity. That last choice is always possible because each slip changes parity by zero or one. Multiplying the starts by five proves the description. The complete bits can be read back from the positions using the same modular inverse, and adjacent bit differences recover the original slips.

## Periods, number of clocks, and least departure from equal gaps

On the grid after dividing by 15, a transversal has d starts in a cycle of length \(2d\). A translation by d complements it, so its smallest period q divides \(2d\) but not d, hence \(q=2m\) with \(m\mid d\) and \(d/m\) odd. When \(d=2^h\), this forces period \(30d\) for *every* optimum in the orientation. There are \(2^{d-1}\) normalized patterns, and \(2^{d-1}/d\) up to integer translation: every minimal-period pattern has precisely d different translations containing zero, one for each start.

For even d, the optimal cutoff need not make the progression look very irregular. Select the even positions in the first half of the \(2d\)-grid and the odd positions in the second half. This is a transversal whose gaps are all **30** except for one **15** and one **45**. No equally spaced pattern is permitted for even d, since then one antipodal pair would contain both starts or neither; the two deviations above are the minimum possible because the gaps must sum to \(30d\). In particular one can force an arbitrarily long primitive clock with only two exceptional gaps. At \(d=2\) this is the literal 15/45 pattern of the alternating slips; the same pair of corrections survives in every power-of-two period.

Thus a long period need not mean a diffuse gap spectrum. Most local readings can look like an exact progression, while two signed seam corrections carry its full period. This is a statement about the marked tetrahedral model, not a general packing result for other cutoffs.
