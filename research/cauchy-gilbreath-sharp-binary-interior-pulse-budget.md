# Sharp Gilbreath pulse budgets with a binary interior

[Gauss's linear pulse bound](https://github.com/eliottcassidy2000/math/blob/99111036bb3eb9ca8cb48ef3e3997000d9e59cbb/research/gauss-gilbreath-linear-cooling-by-max-height-zero-history.md) cools k columns of height at most H after k(H−1) ones on the binary right boundary, with zeros arbitrarily placed. Here that bound is proved sharp for **every dyadic k and every H≥2**. More generally, if the k−1 interior columns are binary initially, their exact worst-case budget is
\[
k+2^{\operatorname{popcount}(k-1)}(H-2).
\]
Thus at a nondyadic distance and H>2 an optimal obstruction to Gauss's full bound would have to exploit a nonbinary interior.

## Binary transfer and the upper bound

Set r=k−1, w=2^popcount(r). Let y(t) be the binary column adjacent to the last (leftmost) column, and b(t) the binary boundary. For r=0 these are the same. On the binary interior the update is XOR, so with forward time shift S,
\[
b=(1+S)^r y.
\]
Its w live taps are given by Lucas's formula. Before a leftmost state initially at most H cools, at most H−2 ones have occurred in y, since each 1 reduces a hot state by exactly one. If it is still hot at time T, the number of boundary ones at indices t with 0≤t<T−r is at most w(H−2): each such stencil uses only y(0),…,y(T−1), and each y-one contributes to at most w boundary sites. The last at most r boundary inputs add at most r. Therefore k+w(H−2) boundary ones force cooling, even if the time between pulses is arbitrary.

## A sharp controlled word at every k

Prescribe y(0),…,y(T−1) with exactly H−2 ones, placed at least k apart and within [r,T−r−1], for a sufficiently large T. All their stencil footprints are disjoint and completely inside [0,T−r−1]. They create exactly w(H−2) boundary ones there. Now choose y(T),…,y(T+r−1) successively so that all r remaining boundary inputs at t=T−r,…,T−1 are ones. This system is triangular: each equation has coefficient one on the new highest-index y(t+r). For H=2 the same construction just has no prescribed early ones.

Extend y in any way beyond these values. Define the successive binary columns to its right by applying 1+S, until the boundary b is obtained. They satisfy the forward strip update by definition. Start the last column at H. At time T it is still 2 despite w(H−2)+r boundary ones, proving sharpness. For k=1 the triangular tail is empty and the same construction is literal.

When k is a power of two, r=k−1 has every low binary digit set, so w=k and the threshold becomes k(H−1). A particularly simple sharp witness then uses y(t)=1 exactly at t≡k−1 mod k; its full k-tap XOR makes b(t)=1 at every time. This upgrades the cap-two sharpness in Gauss's note to all caps at dyadic distance. It is a *controlled-input* result, analogous to [the Rule 30 inverse-stack reset certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/fe954cabde7681c79ba58796740d4a3ade9eab45/abstract-concepts/rule30-nine-layer-reset-sharp-prefix.md); it gives no assertion that an actual prime column supplies the controlled boundary or stays binary.
