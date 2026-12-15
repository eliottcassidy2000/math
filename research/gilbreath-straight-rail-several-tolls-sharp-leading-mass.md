# Several straight-rail tolls have asymptotically additive maximal footprint

Use the [straight sibling-triangle formula](https://github.com/eliottcassidy2000/math/blob/ec49583318dd34f3f62e55ba406bb834da90b622/research/gilbreath-straight-rail-exact-sierpinski-odd-mass.md) and the [sharp single-toll constant and paired-bit maximizers](https://github.com/eliottcassidy2000/math/blob/8efbd0b0cdb15ce0c640b952ea9ad5cd33798ef3/research/weil-gilbreath-straight-rail-sharp-single-toll-footprint.md).

**Result.** At width R=2^m, for any fixed number s of odd sibling tolls, the greatest possible odd mass in their own straight sibling triangle is
```
(3s/7 + o(1)) 3^m .
```
Thus even though the triangle adds the footprints by XOR, cancellation cannot improve the leading coefficient of the uniform s-times-single upper bound. In fact the construction works with relative error o(1) compared to (3s/7)3^m if log(s)=o(sqrt(m)).

**Intersection estimate.** A cell with endpoints [l,r] occurs in the footprint of k iff l<=k<=r and (k−l)&(r−k)=0. For two tolls k<h put delta=h−k. A common cell requires j=k−l>=0 and u=r−h>=0 with
```
j & (u+delta) = 0,       (j+delta) & u = 0.
```
For an upper bound drop the constraints j<=k and u<=R−1−h but keep their m-bit widths. Read the bits of j,u,delta from low to high, retaining the two carries in j+delta and u+delta. With state order 00,10,01,11 (first bit is carry of j+delta), the transition-count matrices for delta-bit 0 and 1 are
```
A0 = [3 0 0 0; 1 1 0 0; 1 0 1 0; 1 0 0 1]
A1 = [1 0 0 1; 0 1 0 1; 0 0 1 1; 0 0 0 3].
```
Each row enumerates the four choices of the new (j,u) bits, discarding those with a bitwise conflict. A single matrix has maximum row sum 3; either mixed pair A0*A1 or A1*A0 has maximum row sum 6, instead of 9. Thus if delta has B disjoint adjacent mixed bit pairs, the overlap is at most 3^m (2/3)^B. Carries and bounds at the top can only reduce this count.

**Choose separated maximizers.** Take L=max(1,ceil(log2 s)) and choose s distinct periodic base-4 fractions alpha_i with a repeating word of length L on the digits 1 and 2. Put k_i=floor(2^m alpha_i). Their binary prefixes have every disjoint pair equal to 01 or 10 and are therefore individually maximizing; they are distinct once m>=2L. The difference of two fractions is a nonzero rational in (0,1) with denominator dividing 4^L−1. Its purely periodic binary expansion (period divides 2L) contains both bits. The difference of the two truncations equals its m-bit prefix as an integer or that prefix plus one. Adding one changes only its final run of ones and the preceding bit (at most 2L+1 bits). Consequently every pair delta has at least m/(2L)-O(1) disjoint mixed pairs, by splitting the unchanged prefix into intervals of length 2L.

At a cell covered by j footprints the XOR mass is at least j−2 binom(j,2). Summing gives at least the sum of the s sharp single masses minus twice the sum of their pair overlaps. The latter, relative to s3^m, is O(s*(2/3)^(m/(2L))). This tends to zero for fixed s or log(s)=o(sqrt(m)). The sum of the individual footprints is an upper bound with the same leading term.

**Finite two-toll observation, not a general exact maximum theorem.** Exhaustive comparisons of all pairs through m=8 give maxima 2,6,20,60,186,568,1740,5302. For m=3 through 8 the unique maximizing pair is floor(2^m/3) and its reflected index; the general proof above needs no such finite-maximizer classification.

This is a sharp parity-array limitation inside the straight sibling triangle. The examples are arbitrary sibling tapes, not certified integer routes on actual primes. A prime-wall proof would need to constrain actual toll positions or jointly use the route turns or arithmetic. The [actual-prime straight Newton rank test](https://github.com/eliottcassidy2000/math/blob/c5042e961c0190ef02d395ccbaeb78ce090c32d8/research/gilbreath-straight-rail-prime-anchor-newton-block-tolls.md) supplies a separate direct mechanism.
