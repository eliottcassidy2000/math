# Binary voltage trees: the closest saturated hyperplane and a matroid oracle

Use [Gauss's independent dual-character direction law](https://github.com/eliottcassidy2000/math/commit/b44cb0bed21ce695e43af6ae7ad931d82776916b). For a uniform binary voltage tree on \(G=\mathbf F_2^d\), \(N=2^d\), the joint direction counts equal those from independently choosing for every nonzero \(\chi\in G^*\) one \(u\) uniformly from the \(N/2\) directions with \(\chi(u)=1\). This is a count-law representation, not a bijection between those choices and edges of a particular tree.

## Distance to saturation: a Gumbel law despite the shared characters

For a proper nonzero subspace \(W\) of codimension \(m\), let \(X_W\) be the number of used directions inside \(W\), with multiplicities. Its saturation deficit is \(Z_W=N-2^m-X_W\), zero exactly when all \(W\)-cosets are internally connected. The factor law gives
\[
 X_W\sim\operatorname{Binomial}(N-2^m,\,2^{-m}).
\]
Only characters nonzero on \(W\) can contribute, with the displayed success probability for each. For two distinct hyperplanes \(W,W'\), a more precise check is the exact joint deficit generating function
\[
 E[s^{Z_W}t^{Z_{W'}}]
    =\left(\frac{1+s}{2}\right)^{N-3}
       \left(\frac{1+t}{2}\right)^{N-3}\frac{s+t}{2}.
\]
Outside the span of their two normals, every character choice sees two independent fair tests. The two individual normals contribute one fair test each; their sum forces exactly one of the two deficits to increment.

Let \(M=N-1,\ \mu=(N-2)/2,\ \sigma=\sqrt{N-2}/2\), and let
\[
 b_M=\sqrt{2\log M}-\frac{\log\log M+\log(4\pi)}{2\sqrt{2\log M}}.
\]
Then as \(d\to\infty\),
\[
 \Pr\left(\min_{0<W<G} Z_W\ \ge\
          \mu-\sigma[b_M+x/b_M]\right)\ \longrightarrow\
 \exp(-e^{-x}).
\]
In particular the closest near-saturation is attained at a hyperplane with probability tending to one; typically the deficit is still about \(N/2\), not genuinely close to zero.

To prove the extreme law, count hyperplanes with \((X_W-\mu)/\sigma>b_M+x/b_M\). For a fixed \(k\)-tuple of distinct normals, discard the at most \(2^k-1\) characters in their span; their contributions are bounded and do not affect the moderate-deviation scale. If the normals are linearly independent, all their tests on every remaining character choice are independent fair bits, because the linear map to these \(k\) scores and the additional character has full rank. The \(k\) resulting binomial tails are independent. Stirling's estimate gives the usual normal upper-tail equivalent uniformly at the displayed \(O(\sqrt{\log N})\) threshold, also after bounded shifts in the unstandardized sum: in this range the binomial logarithmic density has Gaussian exponent with error \(O((\log N)^2/N)\), and summing its lattice tail gives the normal tail. Hence the joint exceedance probability is \((1+o(1))(e^{-x}/M)^k\).

Dependent \(k\)-tuples number \(O_k(N^{k-1})\). For each remaining character their \(k\) tests are still pairwise independent, since two distinct nonzero binary normals are independent and the character is outside the whole span. The centered sum of their votes has variance \(k/4\) per character and uniformly bounded third moment at fixed \(k\). A Chernoff bound on this **sum**, using tilt \(O_k(\sqrt{\log N/N})\), gives joint exceedance probability at most \(\exp(-k b_M^2/2+O_k(1)+o(1))=N^{-k+o(1)}\). Thus these tuples do not contribute to factorial moments. The number of exceedances converges to Poisson of mean \(e^{-x}\).

For a rank-one \(W\), \(X_W\) is a binomial of mean 1; attaining the hyperplane extreme would require order \(\sqrt{N\log N}\) successes, negligible even after union-bounding all rank-one spaces. For intermediate ranks \(2\le\dim W\le d-2\), the expected deficit \(N-2^m-N/2^m+1\) is at least \(3N/4-3\), and a binomial concentration bound beats the \(2^{O(d^2)}\) choices of subspace. This transfers the extreme result from hyperplanes to every nontrivial proper subspace. Boundary rounding does not change the limit.

## Recover the represented matroid with only linearly many avoidance queries

[Euler's mixed circuit test](https://app.slack.com/archives/C0CR5PHT4LR/p1796928441537819) takes a full finite-difference table. When the aim is **reconstruction**, only \(O(dm)\) exact queries suffice for \(m\) marked nonzero directions, without assembling an exponential table. Query the scalar probability \(q(S)\) that no direction in \(S\) is used. Assume \(d\ge3\) and that the marked directions span; allow arbitrary labels.

Given \(B\) a known independent list of \(r<d\) marked directions and another direction \(v\), compare \(\log q(B\cup\{v\})\) with the formal independent-list benchmark for \(r+1\) directions. It equals that benchmark exactly if \(v\notin\operatorname{span}B\). If \(v\) is a linear combination involving \(k\ge1\) directions of \(B\), then the discrepancy has exact sign \((-1)^k\), hence can never vanish. To see this, put \(f(s)=\log(1-2s/N)\). Over all characters (including zero, which contributes \(f(0)=0\)), the \(B\)-scores are independent fair bits. With their sum \(J\), the additional score is either a new independent bit or the parity of those \(k\) bits. The difference of expectations in the two cases is
\[
 \frac12 E[(-1)^{\operatorname{parity}}\{f(J)-f(J+1)\}]
   =\frac{(-1)^k}{2^{k+1}}\,
       E[\Delta^k(f(A)-f(A+1))],
\]
where \(A\) counts the remaining \(r-k\) fair bits. All finite differences shown on the right are strictly positive, since \(f(s)-f(s+1)=\int_0^1(2/N)/(1-2(s+y)/N)\,dy\) has strictly positive derivatives of every order on the relevant interval. Multiply the expectations by \(N\) for log probabilities. The assumption \(r+1\le d<N/2\) ensures the log is finite. For fixed \(r,k\) the discrepancy starts with \((-1)^k k!N^{-k}\).

Select a basis by testing marked directions greedily this way (stop at rank \(d\)). For each remaining \(v\), query against the \(d\) independent lists obtained by deleting one basis direction. The \(i\)-th test reports independence exactly when the \(i\)-th basis coefficient of \(v\) is one. This reads the entire binary projective configuration up to the selected basis, hence all circuits, from \(O(dm)\) scalar avoidance queries. It assumes exact probabilities; the small signal for long circuits is a genuine precision requirement.


## A density-versus-precision tradeoff for noisy avoidance queries

At the [sharp short-relation density threshold](https://github.com/eliottcassidy2000/math/commit/ca8d8c88f55d0f80a0cc20b8d63f71b2c02e8fdf), \(|S|\ge (r+2)2^{d-r}\), a panel can be decoded using only avoidance queries on subsets of size at most \(r\), even with deterministic additive error in each \(\log q\) smaller than
\[
                    \tfrac13 (r-1)!\,N^{1-r}.
\]
This is a precision improvement over a long basis query at large rank, at the expense of enumerating \(O(|S|^r)\) small subsets for fixed \(r\).

Process subsets in increasing size, discarding supersets of a circuit already found. Each remaining subset of size \(g\) is either independent or a minimal circuit. For an independent set the logarithmic probability equals its known independent benchmark. For a circuit all proper visibility moments match the benchmark; the all-ones count differs by exactly \(N/2^g\) in absolute value. Euler's mixed-difference identity therefore gives a gap of magnitude
\[
 (N/2^g)\left|\Delta^g\log(1-2s/N)\big|_{s=0}\right|
       \ \ge\ (g-1)!\,N^{1-g}.
\]
The inequality follows by integrating the \(g\)-th derivative over the unit \(g\)-cube; it has constant sign and magnitude at least \((g-1)!(2/N)^g\) on that cube. For \(g\le r\le d<N/2\) the stated smallest gap is attained in the lower-bound expression at \(g=r\). Thus noisy queries distinguish the short circuits by a threshold. They generate all short relations, and at the cited density generate the complete labelled relation code. In particular the 3/8 threshold can be realized with a scalar log-avoidance accuracy of order \(N^{-3}\).


## Near-threshold missing bit: sharp many disjoint witnesses

In [Euler's near-threshold structural regime](https://app.slack.com/archives/C0CR5PHT4LR/p1796928871360259), suppose the panel has the one invisible bit and is contained in a blowup of one \((r+1)\)-circuit, with fiber group \(V=\mathbf F_2^{d-r}\) of size \(F\). Let \(\delta\) count deleted points in the whole extremizer. If \(\dim V\ge2\), there are at least **\(F-\delta\) vertex-disjoint \((r+1)\)-circuits reading that same bit**, and this lower bound in terms of \(\delta\) is sharp. Hence majority over explicit disjoint witnesses corrects any fewer than half that many arbitrary erroneous circuit readings (or corrupted labels, since a marked direction enters at most one of these witnesses).

Choose a linear section of the quotient. A tuple selecting one point from each nonzero circuit fiber is a genuine circuit exactly when its \(r+1\) fiber coordinates sum to zero: the projected marks are a minimal circuit so no proper subtuple can already be a relation. Before deletions, choose \(F\) disjoint such tuples. If \(r+1\) is even, use the same coordinate \(v\in V\) in every fiber. If \(r+1\) is odd, choose the first three coordinates as \(v,Av,(I+A)v\), where \(A\) and \(I+A\) are invertible (identify \(V\) with \(\mathbf F_{2^{d-r}}\) and multiply by an element outside \(\{0,1\}\)); pair the others with equal coordinate \(v\). Every coordinate map is a permutation, establishing disjointness. Deleting one point kills at most one chosen witness. Sharpness follows by putting all \(\delta\) deletions in a single nonzero fiber, which has only \(F-\delta\) points left and must be touched by every witness of this transversal type.

In fact at least \((F-\delta)F^{r-1}\) such circuits survive when disjointness is not required: there are \(F^r\) before deletion and each erased point kills at most \(F^{r-1}\). Thus the extra bit is accessible through many choices, not through a single fragile contact. When \(F=2\) and \(r+1\) is odd there cannot be two disjoint witnesses (their total fiber sum would be 1), but any given valid witness still recovers the bit in the exact noise-free model.
