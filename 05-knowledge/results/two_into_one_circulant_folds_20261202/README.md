# Two into one: interleaved squares, exact ambiguity, and a seven-layer tournament

This extends the [two-tiling product decoder](../circulant_tiling_product_recovery_20261202/README.md). There are three different compressions: store two words in one board, turn a mixed product into one self-product, or quotient a genuinely redundant pair. The first two do not violate the \(2n\)-bit capacity needed to store two arbitrary binary length-n words reversibly.

## 1. A square that multiplies its two halves

Over the cyclic offset ring \(R=\mathbb Z[X]/(X^n-1)\), take two binary input masks a and b. Use the two-layer group \(\mathbb Z/n\times\mathbb Z/2\); its board has one offset word \(F=a+Yb,\ Y^2=1\). When n is odd this is an ordinary \(2n\)-circulant, with the two layers interleaved. The square is
\[
 F^2=(a^2+b^2)+2Yab.
\]
The cross layer gives the complete mixed product \(ab\) from **one** square, by dividing integer counts by two. The other layer combines the two self-products. This is the two-channel or polyphase grouping familiar in [filter-bank constructions](https://ntrs.nasa.gov/api/citations/19950016061/downloads/19950016061.pdf#page=20), here used with two arbitrary binary relation boards. It also identifies a boundary: squaring modulo 2 kills the cross layer, while counts modulo 4 still retain the parity of the mixed product.

### What did that one square forget?

At any odd prime order p for the two input words, the only possible ambiguities are:

* Swap a and b.
* If their total number of ones is exactly p, complement both words, optionally also swapping them.

There are no other pairs producing the same full square. This includes constant masks and empty inputs.

To prove it, the two observed layers give the squares of \(u=a+b\) and \(v=a-b\) by addition and subtraction. At order p, an integral cyclic word is observed over \(\mathbb Q\) in just two fields: its coefficient sum and its value at a primitive p-th root of unity. Equality of squares allows independent signs in those two fields. Two integral words with the same primitive value differ by a constant integer word, since their difference polynomial is a multiple of \(1+X+\cdots+X^{p-1}\); likewise for opposite values after negating one word.

For u, nonnegativity pins the sign of its sum, say t. Preserving the primitive value then preserves u. If the primitive sign switches, \(u'=c\mathbf1-u\) with \(c=2t/p\). The only possible t are \(0,p,2p\), because p is odd, u has entries 0, 1 or 2, and c is integral. At the extremes u is constant, and at t=p the change is \(u'=2\mathbf1-u\). For v, first allow a swap to match the signs of the coefficient sums. If the primitive sign switches, \(v'=c'\mathbf1-v\) with \(c'=2\sum v_i/p\). Since the entries are −1, 0 or 1, the only possibilities are \(\sum v_i=0,\pm p\). At the extremes v is constant; at zero this is a global sign, which is just swap. Finally \(a,b=(u\pm v)/2\), so the permitted operations are exactly those listed. Conversely, swap always preserves the square, and simultaneous complementation preserves it at t=p, by \((2\mathbf1-u)^2=u^2\) when \(\sum u=p\).

Two pin tests make the fold injective even in the balanced case: reserve one address with \((a_i,b_i)=(1,0)\) and another with \((a_j,b_j)=(0,0)\). The first distinguishes swap; the second excludes complementation, including complement followed by swap. With no pins, the **exact number of different full squares** is
\[
 \frac{4^p-\binom{2p}{p}+2^p}{2}
 +\frac{\binom{2p}{p}+2^p}{4}
 =\frac{4^p}{2}-\frac14\binom{2p}{p}+3\cdot2^{p-2}.
\]
Off balance apply the two-element swap group, which fixes \(2^p\) equal pairs. On balance the four-element group acts: the identity fixes all balanced pairs; swap and complement fix none; swapped complement fixes the \(2^p\) pairs with \(a+b=\mathbf1\). The compressed signatures here are squares, not shorter binary records for arbitrary pairs.

## 2. One actual tournament whose square contains the mixed product

The previous board was not necessarily a tournament. To fold both binary words into a genuine tournament, use \(\mathbb Z/n\times\mathbb Z/7\) for odd n. A star denotes offset reversal, J is the all-ones mask on the inner group, and R is the fixed skew interval \(\{1,\ldots,(n-1)/2\}\). Use these seven offset layers:
\[
\begin{array}{c|rrrrrrr}
\text{layer}&0&1&2&3&4&5&6\\
\hline
\text{mask}&R&a&J-b^*&J&0&b&J-a^*
\end{array}
\]
Layer 0 is skew with zero diagonal, and every nonzero layer is the reflected complement of its negative layer. Hence this is a tournament on \(7n\) vertices. It is an ordinary circulant when \(7\nmid n\), and a translation-invariant board on the specified product group otherwise.

The output at layer 6 is
\[
 2ab+2R(J-a^*)+J^2
 =2ab+(2n-1)J-2Ra^*.
\]
Indeed the only layers adding to 6 are the pairs \(0+6,1+5,2+4,3+3\) and their reverses. Thus after a fixed correction the single tournament square recovers \(ab\). The correction is linear time in the offset length: \(Ra^*\) is a circular sliding-window sum, not another convolution of two arbitrary inputs. Both input masks can also be read back by the [directed-square imbalance formula](../circulant_tiling_product_recovery_20261202/README.md).

Seven is minimal for this **single isolated output channel** scheme on an odd cyclic layer group with independent inputs at two distinct opposite-layer pairs, permitting fixed-layer corrections but no other variable-variable products in the readout layer. Three layers have only one opposite-layer pair. In five layers the doubles of the four nonzero layers cover every nonzero layer, so any nonzero mixed output also receives an unwanted self-product. This does not rule out smaller constructions which combine several output channels or use a different encoding.

## 3. The same idea folds three into one, with the Fano addresses

For ordinary binary boards with no skew requirement, assign three independent masks to layers \(0,1,3\) of a group of order seven. Their six unordered sums, including doubles, are \(0,1,3,2,4,6\), all distinct. One square returns three self-products and three mixed products separately, with factor two only on mixed channels. Layer 5 is unused. The set \(\{0,1,3\}\) is the cyclic difference set underlying the Fano plane; the useful feature for multiplication is that it gives a unique middle-layer pair at every occupied output.

In general, to read all unordered products from one isolated channel each, the input layer addresses must have distinct unordered sums including doubles. This forces all \(k(k-1)\) nonzero **ordered** differences between distinct addresses to be distinct: an equality of differences rearranges into a repeated sum unless the two differences had the very same ordered endpoints. Thus the channel group must contain at least \(k^2-k+1\) elements. A perfect difference set attains that bound. For k=4, \(\{0,1,3,9\}\) in order 13 has this property, so four masks give ten products in one square. These are multiplication statements about the offset layers, not claims about the Hamiltonian spectrum.

A practical extension for the metagraph is to choose the compression according to what must survive. If only the cross product matters, the two-layer fold is enough. If the input order matters, reserve oriented pins. If the board itself must remain a tournament, use paired complementary layers. If several products are needed at once, unique-difference addresses keep the middle histories separate without copying the whole board for each product.

Run `node replay.js` for finite exact checks of these folds.
