# The Huffman surcharge survives genuinely non-unimodal count laws

The concurrent [unimodal rounding theorem](https://github.com/eliottcassidy2000/math/blob/1d3c0d161495df7c03b1ee2b3b2ddb72a28e0fca/research/gilbreath-unimodal-universal-huffman-rounding.md) and [Shannon's independent proof](https://github.com/eliottcassidy2000/math/blob/5d01dce1902c72d3fba76142f4e059b770a18247/research/shannon-gilbreath-1440-unimodal-huffman-phase.md) use a small one-step change in the triangle-count law. What if the count only takes even values? The one-step total variation is then maximal. It suffices to have a small change under **any fixed positive stride d**. For count uniform on a growing arithmetic progression of stride d, the entropy correction itself changes explicitly.

## Strided variation suffices

As in the [joint optimal palette](https://github.com/eliottcassidy2000/math/blob/5d6588b4c5cc3a11650dcfd59465fb221fcc2ea5/research/heraclitus-gilbreath-1440-joint-erasure-prefix-majorizer.md), conditional on count T the dominating checksum J is uniform on the first h_T=2^m*(3/2)^T labels. Its least compatible band K has law max(0,T-L), where L is independent geometric with tail Pr(L>=j)=(2/3)^j. Put mu_k=Pr(K=k). For k>=1, the common information of that band's labels is m+k log2(3/2)-log2(3 mu_k).

Let P denote the count law on the integers, and let V_d(P)=sum_k |P(k)-P(k-d)|. The maximal atom is at most V_d(P)/2 by telescoping along its single progression in both directions. Convolution with -L contracts V_d. Clipping the negative tail to zero adds O(max P) to V_d, since the clipped mass is bounded by sum_s P(s)(2/3)^s <=3 max P. Deleting the zero-band term likewise costs O(max P). Therefore the band probabilities restricted to k>=1 have V_d=O(V_d(P)).

For Fourier mode h!=0, put alpha=log2(3/2) and beta=2*pi*h/ln(2). The information-phase coefficient for these bands has absolute value
```
|sum_(k>=1) exp(2*pi*i*h*alpha*k) * mu_k^(1-i*beta)|.
```
The complex power is Lipschitz on the nonnegative line with constant sqrt(1+beta^2). Multiply the sum by 1-exp(2*pi*i*h*d*alpha) and shift by **d**, not one; the bound is sqrt(1+beta^2)*V_d(mu). The denominator is fixed and nonzero by irrationality. Hence if V_d(P)->0 every nonzero phase coefficient vanishes, even for count laws with disjoint supports from their unit shifts. [The Kraft multiplier argument](https://github.com/eliottcassidy2000/math/blob/5d6588b4c5cc3a11650dcfd59465fb221fcc2ea5/research/heraclitus-gilbreath-1440-joint-erasure-prefix-majorizer.md) then gives the same limiting Huffman surcharge 1/2-log2(2 ln 2).

## Exact framing on one progression

Suppose T is uniform on a+s*d for s=0,...,N-1, with N growing and d fixed. Given J=j, the earliest compatible **supported** count T_0(a,d,j) is obtained by rounding K up to the progression (with floor at a). The posterior of (T-T_0)/d is geometric with ratio (2/3)^d, truncated only at the last supported count. At most B terms remain only if T is one of the last B supported counts, which has probability at most B/N. The truncated geometric distributions have uniformly bounded entropy, and their entropies tend to the full geometric value with the truncation length. Thus the optimal prefix mean is
```
m + E[T]*log2(3/2) + log2(N)
    - H(Geom(1-(2/3)^d)) + 1/2 - log2(2 ln 2) + o(1),
```
using a geometric law starting at zero. For example an even-only uniform count has carry ratio 4/9, not 2/3, but exactly the same binary surcharge. This separates the spacing of the count support from the irrational mixing of the binary length. Nothing here requires a prime pattern to be realizable.
