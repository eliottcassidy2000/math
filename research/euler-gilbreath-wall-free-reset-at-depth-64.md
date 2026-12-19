# The 23,308 off-wall reads certify a full binary reset at depth 64

The [wall-free exact two-level observer](https://github.com/eliottcassidy2000/math/blob/41818d82dd3044fd47682c167a87d1610d134af4/research/hadamard-gilbreath-wall-free-two-level-supports.md) on the 8,192-half-gap panel need not scan the full triangle. Its final color queries are at depth **61**, and at depth **64 every cell**, not only the wall, has support contained in {0,1}. Since parity is already fixed, these supports are singletons. The rest of the triangle follows without another interior color or a two-row evaluation: binary absolute difference is XOR.

A prefix replay of the same observer gives the following global support maxima (depth 0 is the supplied half-gap row):

| depth | cumulative off-wall mod-4 bits | largest supported value anywhere |
|---:|---:|---:|
| 59 | 23,301 | 5 |
| 60 | 23,304 | 4 |
| 61 | 23,308 | 2 |
| 62 | 23,308 | 2 |
| 63 | 23,308 | 2 |
| 64 | 23,308 | 1 |

To replay, take the original standalone code, build the actual color rows only through t=64, and loop its two-level observer only through that row. After each filter set high to the maximum over the per-cell max values including i=0; record the cumulative bits and high. Keeping the early wall checks gives bad=0 through depth 64. This truncates both the supplied off-wall color triangle and the two-level certificate calculation to 64 rows. The source upper bounds are still the observed individual half-gaps and the mod-4 answers are still measured; there is no general fixed-64 reset claim and no proof of Gilbreath's conjecture. The mechanism after reset is exactly the Rule 90 shear used in the modulo-two comparison, now justified as the full integer evolution on the certified binary row.