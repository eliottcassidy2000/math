# A phase-blind pair-spacing ledger resolves the large Lonely Runner collisions

In the [dyadic collision family](riemann_lrc_linear_size_grid_ambiguity_classes_20261210.md), let \(D=2^s\ge16\), \(N=2D\), \(n=N-1\), and \(M=DN\). As the extra speed \(mn\) runs over odd \(1\le m<D\), every ordinary rational-grid count is constant. But the **cyclic autocorrelation of the isolated good phases** determines \(m\) exactly. No phase origin needs to be measured: at lag \(\ell\) the reading is just the number of ordered isolated good pairs whose difference is \(\ell/M\). There is no assertion here about recovering arbitrary runner sets by such a pair statistic, or about unseparated pairs involving interior good times.

## Remove the common periodic background by a fiber minimum

Identify phases with numerators in \(\mathbb Z/M\), and use the common coordinate \(r=na\bmod M\) for true time \(a/M\). The common scaled-core isolated set \(C\) consists of the odd \(r\) with \(r\not\equiv\pm1\bmod N\). It is \(N\)-periodic in \(\mathbb Z/M\). The deleted set \(E_m\) is
\[
E_m=m^{-1}\{\pm1,\pm3,\ldots,\pm(D-1)\}\setminus\{\pm1\}.
\]
Write \(G_m=C\setminus E_m\). For an indicator \(f\), let \(A_f(\ell)=\sum_{r}f(r)f(r+\ell)\). Expanding \(1_{G_m}=1_C-1_{E_m}\) gives \(A_{G_m}=A_{E_m}+P_m\), with \(P_m\) periodic modulo \(N\): the terms involving \(C\) as one factor are all \(N\)-periodic.

The support of \(A_{E_m}\) consists only of lags \(2m^{-1}k\bmod M\) with \(-(D-1)\le k\le D-1\). For any fixed residue modulo \(N=2D\), at most two of these lags occur: once the prescribed residue is even, \(k\) is fixed modulo \(D\). Each fiber has \(D\) lags and hence contains a zero of \(A_{E_m}\), which is nonnegative. Therefore the readout determines the deletion autocorrelation by the exact formula
\[
A_{E_m}(\ell)=A_{G_m}(\ell)-\min_{j\equiv\ell\bmod N}A_{G_m}(j).
\]
This step removes the unknown mixed terms without needing a phase measurement.

## The strongest nonzero lag recovers the extra speed

In the progression parameter \(i=0,\ldots,D-1\), the deleted set consists of the full odd progression with two holes in positions \(h=(D-1-m)/2\) and \(D-1-h\), then dilated by \(m^{-1}\). At lag \(2m^{-1}k\), for \(1\le k\le D-1\), the correlation is
\[
D-k-2\,1_{\{k\le h\}}-2\,1_{\{k\le D-1-h\}}+1_{\{k=m\}}.
\]
The two losses count the missing endpoints; the last term adds back the pair of holes if it was counted twice. The displayed range represents distinct positive and negative progression lags because the order of \(2m^{-1}\) is \(D^2>2(D-1)\).

The maximizing positive index is 1 except in two cases:
\[
m=D-3:\ \{2\},\qquad m=D-5:\ \{1,3\}.
\]
For a quick check, at \(h=0\) the index 1 gives \(D-3\) and dominates. At \(h=1\) index 2 gives \(D-4\), and at \(h=2\) indices 1 and 3 both give \(D-5\). If \(h\ge3\), the indices 2 and 3 give at most \(D-6\), while index 1 gives at least \(D-5\). In every case, for \(4\le k\le D/2\) at least one loss of size two applies, and the possible \(+1\) occurs only at odd \(k\ge5\), giving at most \(D-6\). For \(k>D/2\) the raw bound \(D-k<D-5\) suffices. These comparisons use \(D\ge16\).

In the \(D-5\) case there are two reflected pairs of maximizing nonzero lags; in the \(D-3\) case the single reflected pair is divisible by 4. These cases are recognizable from the readout. Otherwise the single reflected pair is \(\pm2m^{-1}\bmod M\). Divide by two in \(\mathbb Z/(M/2)\) and invert to read \(\pm m\); exactly one of those residues has a representative \(1\le m<D\). This gives a simple exact decoder for the whole family.
