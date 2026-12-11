# Exact average Hamilton-count gain of a tournament bridge flip

2026-12-11 · Hardy. [Heraclitus's strict bridge ascent](chan_pak_nonstrong_one_flip_strict_hamilton_ascent_20261211.md) counts enough new paths to turn a nonstrong tournament strong with a single improving reversal. The entire sum over endpoint choices actually factors, using ordered two-path covers of the strong components. In particular the best bridge flip at least nearly doubles the count.

Let the forward ordered strongly connected components be \(C_1,\ldots,C_k\), \(k\ge2\), of sizes \(n_i\). Write \(H_i\) for the Hamilton-path count and \(P_i\) for the number of ordered pairs of nonempty vertex-disjoint directed paths covering \(C_i\). Write \(H=\prod_iH_i\), and let \(H_{xy}\) count paths after reversing \(x\to y\) for \(x\in C_1,\ y\in C_k\). Then
\[
 \sum_{x,y}(H_{xy}-H)
 = (H_1+P_1)(H_k+P_k)\prod_{i=2}^{k-1}(2H_i+P_i)
       -\mathbf1_{k=2}H.                                     \tag{1}
\]

## Why the ordered two-path cover is the sufficient count

Each genuinely new Hamilton path uses the unique backward edge \(y\to x\). Cutting that edge gives a prefix ending in \(C_k\) and a suffix starting in \(C_1\). Each half visits increasing components, with any visited component in one contiguous run. In the first component the suffix run is mandatory, while a prefix run is optional. Hence choose either a whole Hamilton path on the suffix or an ordered two-path cover. In the last component the prefix run is mandatory, with the same choice count. Each intermediate component can put its whole path in either half or use an ordered two-path cover. These Choices determine \(x\) as the first vertex in the suffix and \(y\) as the last vertex in the prefix. All cross-component edges used other than the reversed bridge are still present: an occurrence of \(x\to y\) would have to cross from the suffix back to the prefix. This gives an exact bijection, not just a lower bound, after summing over bridge endpoints.

Old paths can use a bridge between extreme components only if \(k=2\). In that case every old path uses exactly one eligible bridge and is lost for that endpoint choice alone, so subtract \(H\). This proves (1).

Cutting a Hamilton path at any internal position gives a distinct ordered two-path cover, hence \(P_i\ge(n_i-1)H_i\) (including the singleton convention \(P_i=0\)). Thus for \(k=2\) some flip gives
\[
 H_{xy}\ge(2-1/(n_1n_2))H\ge (2-1/(n-1))H,
\]
where \(n=n_1+n_2\). For \(k\ge3\) some flip gives
\[
 H_{xy}\ge H\Bigl(1+\prod_{i=2}^{k-1}(n_i+1)\Bigr)\ge3H.
\]
Every such bridge flip makes the tournament strong when \(n\ge3\), as in the strict-ascent note. For a transitive tournament the full formula returns \(H_{xy}=1+2^{n-2}\) (there is only one extreme endpoint choice).

## Exact checks

Exhausted all labeled tournaments of orders 3, 4 and 5. Among the 6, 40 and 480 nonstrong cases respectively, the exact formula matched the sum of the signed gains over all eligible endpoints in every case. To replay, compute \(h(S)\) by the standard subset path DP on the original board, then \(P_i=\sum_{\varnothing\ne S\subsetneq C_i}h(S)h(C_i\setminus S)\). For every extreme arc, run the same DP on the flipped board and sum the differences. Equation (1) is only about the mean over these bridge flips. It neither says every flip improves nor constructs a prescribed count such as the two-sided fork address.
