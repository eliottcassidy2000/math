# Four noisy composite sites: exact fastest agreement at row 88

In the standard cutoff-2909 window [967754,968226], choose any four among the ten composite candidates of the forced hot block. Read presence at each site, allowing one wrong report. Compare depth of equality with the genuine trace, not minimal NFA width. The exact relation is:
```
worst coalescence depth with one lie = worst coalescence depth with two erasures.
```
For the upper bound, all true answers are absent, and any admissible report and consistent rival are each at distance at most one per leg, so the rival can contain at most two of the four forbidden sites. Every such rival occurs in one of the languages retaining just two exclusions. Conversely every tape from any retained-pair language is within two flips of all-absent, and admits some report within one flip of both its answers and the true answers. The genuine tape belongs to every admissible report language. Hence at any row all noisy languages are singletons exactly when every retained-pair language has coalesced. This generalizes to e lies and 2e erasures (provided 2e is within the panel size) for binary site facts. It need not equate the memory widths of the two observers.

Use [the exhaustive pair table](https://github.com/eliottcassidy2000/math/blob/cf58dc4428e211140150a2446873244ade8f6ec7/research/gilbreath-peak-exact-two-composite-width158.md). Enumerate the 210 four-site subsets and take the maximum depth of their six pairs. The smallest possible value is **88**; exactly four subsets attain it. The [prior low-width bank](https://github.com/eliottcassidy2000/math/blob/391633b09a19ed97a7437668af63a3d9cebb64df/research/gauss-gilbreath-peak-four-noisy-site-reports.md) has worst depth 101 and worst measured width 428. Replaying the five reports for each of the four fastest banks gives the following, entries in order all absent then first, second, third and fourth falsely reported present (each is [width,depth]):
```
{"C":[14957561,14957801,14957827,14957837],"a":[[428,83],[885,88],[549,87],[403,87],[415,88]],"w":885,"t":88}
{"C":[14957581,14957801,14957827,14957837],"a":[[424,83],[870,88],[544,87],[403,87],[414,88]],"w":870,"t":88}
{"C":[14957741,14957801,14957827,14957837],"a":[[424,83],[864,88],[491,87],[476,88],[457,88]],"w":864,"t":88}
{"C":[14957699,14957801,14957827,14957837],"a":[[654,83],[866,88],[798,87],[403,87],[578,88]],"w":866,"t":88}
```
Thus fastest agreement comes with extra memory: 864 is the smallest measured peak among the four depth-88 banks. This is for the fixed ten-site panel and observer, not the unrestricted cut width or the infinite conjecture.
