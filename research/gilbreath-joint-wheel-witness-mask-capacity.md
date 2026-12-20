# Joint wheel witnesses give the five-gap mask capacity

[The earlier density transfer](https://github.com/eliottcassidy2000/math/commit/3b89874bc230d4a33b282c99934a5d8fcd8c19b4) pays for each prime separately. Record one *tuple* of omitted residues instead. The entropy loss of a particular tuple is paid once, even when many primes force the same guard.

## Exact small-wheel decomposition

Write the two integer site sets of named guard \(i\) as \(G_i^0,G_i^1\). For each \(p\le z\), assign one missing residue \(a_p\). The masks that omit this whole tuple form a subcube (or are empty): for each \(i\), retain precisely those bits \(b\) such that \(G_i^b\) misses every \(a_p\) modulo \(p\). Distinct named guards on which both bits remain available have their *full unions* omitting the very same tuple. Forced-choice guards are discarded, not reinterpreted as two-choice guards.

Let \(A_z\) be the number of masks admissible at every prime \(\le z\), and let \(d_z\) be the maximum dimension of a nonempty tuple subcube. Their union is exactly the set counted by \(A_z\). In particular, if \(A_z>0\),
\[
 d_z\le \log_2 A_z\le d_z+\sum_{p\le z}\log_2 p.
\]
No independence of the omissions across primes is needed. Equivalently the \(R\)-guard bank with globally admissible fraction \(\delta>0\) contains a common-small-wheel subbank after deleting at most \(\log_2(1/\delta)+\vartheta(z)/\log 2\) guard names. The remaining cube is guaranteed to pass the small wheel, not necessarily all larger primes. This decomposition applies unchanged to arbitrary finite alphabets by using products of allowed subsets instead of subcubes.

The witness overhead cannot simply be set to zero using only the incidence data: at one binary wheel with options \(\{0\},\{1\}\) for each of at least two names, exactly the two constant words are admissible, and every nonempty witness cube has dimension zero.

## Sharp capacity in span \(H\)

Consider disjoint strict marked guards of at most five gaps, with arbitrary mixing of their actual allowed shapes. By [the five-gap classification and upper sieve](https://github.com/eliottcassidy2000/math/commit/5b30a666ed7b84abe56928a788063a3506b45259), a common-hole subbank in a span \(H\) has \(s\ll H/(\log H)^{8/5}\) guards. For this estimate the hypotheses on the omitted residues are needed only up to \(z=H^\eta\) for any sufficiently small fixed \(\eta>0\), as in [the deletion transfer](https://github.com/eliottcassidy2000/math/commit/0db128bfc7d33553484cef780b41d6e02d6bba5b). More explicitly, a positive fraction of its guards have individual span \(O(H/s)\) by disjointness. A fixed finite parameter stratum with \(m\) marks and \(d\) internal parameters then bounds \(s\) by \(O(H(H/s)^d/(\log H)^m)\) if it supplies a positive fraction of the short guards. The two relevant bounds are \(m=8,d\le4\) and \(m=7,d\le3\); the minimum ratio \(m/(d+1)\) is \(8/5\).

Apply this estimate to the free guards of every nonempty tuple cube; use \(\vartheta(H^\eta)=O(H^\eta)=o(H/(\log H)^{8/5})\). Thus the number \(A\) of globally admissible masks of **any** such bank obeys
\[
 \log_2 A\ \ll\ H/(\log H)^{8/5}\quad(A>0).
\]
The [eight-site two-moving-mark construction](https://github.com/eliottcassidy2000/math/commit/0f734a50b0fb2c37015cca78e20ec330360f65bd) attains the order of magnitude: choose \(s=\lfloor cH/(\log H)^{8/5}\rfloor\) for small fixed \(c>0\), and all \(2^s\) masks pass. Consequently the maximum number of admissible masks in this class and span is \(2^{\Theta(H/(\log H)^{8/5})}\). For a bank of \(R\) guards, the bound gives \(\delta\le 2^{-R+O(H/(\log H)^{8/5})}\); even \(2^{\epsilon R}\) admissible masks, for any fixed \(\epsilon>0\), forces \(H\gg_\epsilon R(\log R)^{8/5}\). The witnesses now cover exponential sparsity all the way down to rate \(2^{-(1-\epsilon)R}\), not just a subexponential loss.

Scope: these are counts of locally admissible masks for disjoint patches in the five-gap model. Neither prime adjacency nor the leading Gilbreath column follows.

## Transfers from the atlas

- [The marked Toda seam](https://github.com/eliottcassidy2000/math/commit/fcfb3abe6798d75e061c01ddf9f88e1b94e99555) requires one center frame before comparing observables; here the common frame is the entire residue tuple.
- [Open-leg Smith transport](https://github.com/eliottcassidy2000/math/commit/b018c57fe9d14b2ee18018de404ca1b42c4ee8d7) separates a simultaneous named allocation from locally optimal cuts. Here fixing one tuple before thinning makes the allocation of discarded names simultaneous.
- [The wired two-row extension](https://github.com/eliottcassidy2000/math/commit/d16f2f0c97567668572ef6fc54f545d434eddb1d) retains shared names across a seam. Here keeping the same names across primes replaces a sum of individual bit losses by the number of coordinates forced by their union.
