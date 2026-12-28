# A linear repeat budget for the first transitive-inflation correction

Let T be a base tournament; replace vertex i by a transitive fiber of size 2^k u_i. Fix h≥3 and take k sufficiently large for the usual linearized run expansion mod 2^(k+h) (e.g. k≥2, k≥h−3 and 2^k≥k+h). Set m=h−2. At this precision the normalized correction (H−1)/2^(k+2) is a linear form in u_i. In its coefficient at i, a directed base word with r visits to i and total excess e of visits to all other labels is irrelevant whenever
```
v_2((r−1)!) + ceil(e/2) ≥ m.
```
In particular r≤2m for any surviving family. More precisely r−1−s_2(r−1)<m, where s_2 is the binary digit sum, giving r≤m+O(log(m+1)). This improves the periodic finite-difference cutoff exponential in h. It counts run excesses, not distinct labels in a return block, and does not bound the size of the physical base.

## Proof

In the [marked run-word expansion](https://github.com/eliottcassidy2000/math/commit/17f5d4aacd00cd5d1a76ae9d5655f41971fe9675), the baseline each uncorrected label with a visits contributes is (−2)^(a−1). For completeness, the odd terms in the Stirling surjection formula satisfy j^(2^k u)≡1+2^(k+2)u log(j⁴)/16 at the stated precision, and the even powers vanish. Products of two corrected fibers vanish since the valuation of their product is at least 2(k+2), and more precisely the use of the logarithm above needs the exponential remainder valuation 2(k+2)−1≥k+h. Thus the published baseline sum one leaves one marked correction coefficient, depending only on r, multiplied by (−2)^e for a base word.

Fix marked label i, the exterior prefix and suffix of the word, and the multiset of its r−1 interior return blocks. Each block starts after i and ends just before returning to i. All their orders give legal directed words of the same weight, and their number is (r−1)!/∏_B a_B!, where a_B is the multiplicity of a block type. Every interior block has length at least two: a length-one return would be a directed two-cycle. Keep one copy of each type and set aside all extra copies. Every label in the extra copies also occurs in the kept word, so the total number of symbols set aside is at most e. Therefore 2Σ_B(a_B−1)≤e. Since v_2(a_B!)≤a_B−1, the whole orbit, including the baseline factor, has valuation at least
```
e + v_2((r−1)!) − Σ_B(a_B−1) ≥ v_2((r−1)!) + ceil(e/2).
```
At or above m it vanishes in the normalized correction. Finally floor((r−1)/2)≤v_2((r−1)!), and Legendre's factorial formula gives the sharper bound. The separate individual-word bound e<m remains available before taking orbits.

This does not identify a small motif list for arbitrary h, establish higher-order terms of the expansion, or apply to nontransitive fibers.

Archive lenses: [linear-degree Walsh error](https://github.com/eliottcassidy2000/each-problem/commit/d774485499f29cda007166bdd08159c74b0cfb0a) similarly suppresses large cores via a physical counting factor; [one connected defect core](https://github.com/eliottcassidy2000/each-problem/commit/e9bc0cf4c62a61bc44194bc677b478e51f03109c) distinguishes fixed-order motifs from a global remainder; [vertex–edge trace compression](https://github.com/eliottcassidy2000/each-problem/commit/39aaef55be4c9befcdfeeb06bbf8f265c33c67ac) retains named physical overlap types under inflation. Here the repeated types are identical ordered return blocks, not merely equal visited sets.
