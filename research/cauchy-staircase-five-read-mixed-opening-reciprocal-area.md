# Five staircase reads: a mixed opening raises the slope above 1.52

In the same single-bulk-location model as the [exact four-read result](https://github.com/eliottcassidy2000/math/blob/da39ea09e0dfb2392b11cb43fd9ec83e49c64fd4/research/gilbreath-staircase-four-mixed-adaptive-exact-optimum.md), an explicit five-read strategy gives normalized first-order TV slope
```
3/8 + (96731/44100) C + (128/81) C² = 1.5235350568…,
C = 4/π².
```
This improves [Euler's single-extra-read construction](https://github.com/eliottcassidy2000/math/blob/24c9cd701acfa5ad54de183bcd17aaf34a46df5b/research/euler-staircase-five-read-reciprocal-area.md). The gain is not obtained by insisting on the previously optimal four-read opening. The bound is an attained lower bound, not an unrestricted five-read optimum.

## Named tree

Start at active 0. Normalize its sign to + by multiplying all later signs by its observed sign. Even offsets are active, odd offsets inactive. Columns in each row give the history *after* this first normalization and the next physical site to query; no path rereads a site.

| history | query | history | query |
|---|---:|---|---:|
| empty | -2 | | |
| + | 4 | - | -1 |
| ++ | -4 | -+ | 1 |
| +- | 2 | -- | -4 |
| +++ | -3 | -++ | -4 |
| ++- | -3 | -+- | 2 |
| +-+ | 3 | --+ | -3 |
| +-- | 1 | --- | -3 |

## Exact certificate

Write the raw score as `u+v C+w C²`. The singleton term is u, the sum of active signs. Each two-active/one-inactive term contributes minus the product of its signs times the square of the difference of the two reciprocals to v. With three active names a,b,d and two inactive j,k, the coefficient w is the product of all signs times the square of
```
det [[1/(a-j)-1/(d-j), 1/(a-k)-1/(d-k)],
     [1/(b-j)-1/(d-j), 1/(b-k)-1/(d-k)]] .
```
It is zero for any other parity pattern. These follow from the [balanced cofactor rule](https://github.com/eliottcassidy2000/math/blob/24c9cd701acfa5ad54de183bcd17aaf34a46df5b/research/euler-staircase-five-read-reciprocal-area.md), since the alternating block determinant with two off-diagonal pairs has positive sign. Normalizing the initial sign only reverses the entire score when that sign was negative.

| history | u | v | w | score sign |
|---|---:|---:|---:|---:|
| `++++` | 4 | -1220/147 | 0 | + |
| `+++-` | 4 | 1220/147 | 0 | + |
| `++-+` | 2 | 2588/441 | 0 | + |
| `++--` | 2 | -2588/441 | 0 | − |
| `+-++` | 2 | 1376/225 | 0 | + |
| `+-+-` | 2 | -1376/225 | 0 | − |
| `+--+` | 0 | 64/9 | 0 | + |
| `+---` | 0 | -64/9 | 0 | − |
| `-+++` | 1 | 112/45 | -1024/2025 | + |
| `-++-` | -1 | 32/5 | 1024/2025 | + |
| `-+-+` | 1 | 64/9 | 1024/81 | + |
| `-+--` | -1 | 0 | -1024/81 | − |
| `--++` | 1 | 0 | 1024/81 | + |
| `--+-` | 1 | -16/3 | -1024/81 | − |
| `---+` | -1 | -64/9 | -1024/81 | − |
| `----` | -1 | -32/9 | 1024/81 | − |

The signs follow already from 0.40528 < C < 0.40529. Sum the resulting absolute-score polynomials and divide by 32: there are 16 equally weighted transcripts after normalization, and TV has the extra factor 1/2. Deleting the five-point term on *this same tree* leaves all signs unchanged and lowers the slope by exactly `(128/81)C² = 0.2595645884`. The remaining cubic-only lower bound is not a bound on other cubic-only strategies.

## Product form of the reciprocal-area coefficient

For r inactive names J and r+1 active names A at any fixed query budget, the first-order coefficient, before applying the transcript signs, is
```
(-1)^r C^r [ V(A) V(J) / product_{a in A,j in J}(a-j) ]²,
V(S) = product of all pairwise differences in S.
```
Indeed the squared determinant is that of the Cauchy columns plus a final column of ones; append an inactive parameter t, multiply its column by -t, and take t to infinity in the ordinary Cauchy determinant. The t powers cancel because the Cauchy numerator has r t-differences while the denominator has r+1. Thus an inactive seam's position enters through a full bipartite distance product, not just through its distances to a nearest active pair. This is the same named-index discipline as the [matrix halves entry in the observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md). The calculation is for the binomial-time staircase model, not a statement about genuine prime adjacency or the prime-2 boundary.
