# Exact one-hot cooling time at every height

[Ramanujan's one-hot theorem](https://github.com/eliottcassidy2000/math/blob/5cad838eca9aa39e637692a98af703a6e4b0536b/research/ramanujan-gilbreath-nondyadic-single-hot-pulse-distance.md) identifies the P-periodic input words of the final hot register under constant-one drive: their polynomials have exact (1+x)-valuation r=P−D, where P is the least power of two at least the depth D. Every word in that valuation class is realized by the binary initial prefix. It gives the exact cooling time when the minimum number of pulses per period divides H−1. Here is the answer for every H, with a single extremizer simultaneously for all heights.

Write w=2^popcount(r), and h=H−1=kw+j with 1≤j≤w. Let s_j be the j-th smallest binary submask of r, beginning with s_1=0 (a submask can use only positions where r has a one). Then the exact worst cooling time is
```
kP + D + s_j.
```
Equivalently get s_j by depositing the bits of j−1 into the one-bit positions of r, from low to high. One word always attains it: the cyclic repetition of x^(P−1−r)(1+x)^r, read from low-degree coefficient to high-degree coefficient. Its pulse positions in a period, numbered from 1, are precisely D+s_j. For D=5 these are 5,6,7,8. For D=12 they are 12,16, giving worst times 12,16,28,32,… as h increases. No new divisibility condition on h is needed.

## The same word minimizes every prefix count

For 0≤r<P, use F(P,r;T) for the least weight of the first T bits across words of exact valuation r, 0≤T≤P. With Q=P/2 split f=f_0+x^Q f_1. If r≥Q, then f_0=f_1 and its valuation is r−Q. Thus for T≤Q the prefix minimum is F(Q,r−Q;T); otherwise it is the full minimum F(Q,r−Q;Q) plus F(Q,r−Q;T−Q). Both minima arise from the same smaller word by induction.

If r<Q, the word g=f_0+f_1 has exact valuation r, and conversely any such g is allowed with arbitrary f_0. For T≤Q, set f_0=0 to attain zero. For T>Q, the combined weight of the whole first half and the observed part of the second half is at least the prefix weight of g of length T−Q, by the binary triangle inequality. Setting f_0=0 and f_1=g attains that bound. Thus in both cases the recursively smallest word is already smallest at every prefix. The recursion gives x^(P−1−r)(1+x)^r: when the high bit of r is one, repeat the smaller word; otherwise prefix it by Q zeros. The full-period weight is w, so the inequality extends to all time prefixes by adding whole periods.

The final hot register loses one unit per pulse until it reaches one. Therefore the pointwise prefix minimizer is the pointwise latest cooling word, giving the claimed order statistic. The same prefix theorem works for every exact valuation class; its application to an arbitrary forced periodic coset would require that the extremizer actually belongs to that coset. Nothing here assumes multiple hot registers or a constant-one prime drive.

Replay: all 65,809 nonzero words of dyadic lengths 1,2,4,8,16 matched the prefix bound at all 1,050,667 nonempty prefixes, using polynomial division to determine exact valuation.
