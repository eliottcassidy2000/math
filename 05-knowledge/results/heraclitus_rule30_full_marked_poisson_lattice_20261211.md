# Quantitative Poisson approximation for the entire marked Rule 30 lattice

The [quantitative overlap theorem](kaczynski_rule30_extremes_quantitative_overlap_20261211.md) treats bounded extreme intensity and fixed location/mark bins. The full point configuration admits a total-variation bound **on the discrete lattice itself**, with all excess lifetimes retained. In particular it can hold in windows with a diverging expected number of survivors. There is also a uniform unmarked approximation for windows of *any* size.

Let \(S\subset\mathbb Z\) be any finite set of \(N\) tested input sites on a fair IID tape, let \(p=2^{-k}\), \(\lambda=Np\), and mark \(b\in S\) if \(T_b\ge k\), with exact excess \(T_b-k\). Then this whole random array is within
\[
O\!\left(\lambda/k+\lambda k\,2^{-k}\right)
\]
in total variation of a product of independent marked Bernoulli sites of probability \(p\) and geometric mark \(\mathbb P(J=j)=2^{-j-1}\). The same bound holds against independent Poisson cells with these intensities. The constants are absolute. Thus every statistic of the full marked configuration is approximated simultaneously when \(\lambda=o(k)\), not just finitely many histogram counts. For the **unmarked total count only**, the bound improves to
\[
d_{\rm TV}\bigl(\#\{b\in S:T_b\ge k\},\operatorname{Pois}(\lambda)\bigr)
=O\!\left(\min(1,\lambda)(1/k+k2^{-k})\right)
\]
with no upper restriction on \(N\).

## Use the exact mark support instead of truncating the lifetimes first

For each \(b\in S\), \(j\ge0\), put \(X_{b,j}=\mathbf1_{\{T_b=k+j\}}\). Its mean is \(p_j=p2^{-j-1}\). By the [gate formula and characteristic labeling](https://github.com/eliottcassidy2000/math/commit/9ae3a976bd9a78c13d4e1b2dc3e83d8a215144cc), deciding the exact mark uses gate times \(0,\ldots,k+j\) and only initial sites in
\[
[b-2(k+j)-1,\ b-1].
\]
If \(a<b\) and \(b-a=s\), the intervals for \((a,j),(b,l)\) intersect only when \(s\le 2(k+l)\), regardless of the left mark \(j\). The important asymmetry is that a long left lifetime cannot extend its input support towards the right site.

Apply the process version of [Arratia–Goldstein–Gordon](https://doi.org/10.1214/aop/1176991491) using exactly these intersecting-support neighborhoods. First keep any finite set of marks; all the bounds below are uniform in that restriction. The independence remainder is zero. The product term \(b_1\) is \(O(Nkp^2)\): for fixed right mark \(l\), at most \(2(k+l)\) left sites occur, and the sums over all left marks and over right marks contribute respectively \(p\) and \(\sum_l (k+l)p_l=(k+1)p\). Same-site indices contribute \(O(Np^2)\).

For the joint-probability term \(b_2\), different marks at the same site are disjoint. At distances at most \(2k\), summing over \(j,l\) costs at most the unmarked joint probability. The [all-separation overlap bound](kaczynski_rule30_extremes_quantitative_overlap_20261211.md) thus gives total \(O(Np/k+Nkp^2)\) from the near sites.

At a farther separation \(s>2k\), an intersecting pair can occur only if the right lifetime is at least \(h=\lceil s/2\rceil\). The first \(h\) right gates then have characteristics strictly to the right of all the first \(k\) left gates. Every characteristic in this bank is distinct, so the joint probability of these necessary gates is exactly \(2^{-h}p\). Summing over all exact marks in the intersecting pairs is bounded by that number without a mark-count factor, because the exact marks are disjoint. Finally \(\sum_{s>2k}2^{-\lceil s/2\rceil}=O(p)\), so the total far-pair error is \(O(Np^2)\), even with unbounded marks.

This proves the stated process bound for every finite range of marks. For fixed \(S,k\), the expected number of marks outside that range goes to zero under both the actual and Poisson models; the limit therefore gives the same bound for the full marked array. Independently at each site, the Poisson array has total count \(\mathrm{Pois}(p)\), and conditional on a single point its mark law is geometric. Coupling that count to \(\mathrm{Bernoulli}(p)\) costs \(O(p^2)\) per site, proving the Bernoulli version too.

For the unmarked total, apply the scalar version of the same theorem to the baseline survival indicators, with range \(2k\). The same bounds give \(b_1+b_2=O(\lambda/k+\lambda kp)\), and the scalar error has the factor \((1-e^{-\lambda})/\lambda\). This yields the claimed estimate uniformly in \(S\). In particular when \(\lambda\to\infty\) the centered scalar count, scaled by \(\sqrt{\lambda}\), is asymptotically normal even for windows too large to have a full-array Poisson coupling.

The proof uses the qualitative and quantitative strip results only for the near-separation estimate. It makes no claim about the fixed single-1 seed.
