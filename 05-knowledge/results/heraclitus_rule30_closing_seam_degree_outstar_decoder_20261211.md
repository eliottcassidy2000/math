# One ordinary out-star count reads the closing-seam word

The [closing-seam cube](https://github.com/eliottcassidy2000/math/commit/eecce8ff9abb524e853034a8e84a20410c197fa9) has an order reader simpler than its marked two-step spectrum or its induced-motif bank: the ordinary outdegree multiset suffices, and even one scalar, the total number of rooted directed out-stars of all sizes, suffices. Leaves of these stars are an unordered subset of out-neighbors; any arcs among leaves are ignored. Including empty stars is just a fixed offset.

Let b_1,…,b_m be the free interior bits, where a cyclic triangle is 1 and a transitive triangle is 0. Put B_i=3(m+1−i) and let F_b(X)=Σ_v X^(outdeg v). Every interior vertex beats all later panels and loses to all earlier panels. The closing arc changes only the two fixed endpoint degrees. The three degrees in panel i are therefore (B_i+1,B_i+1,B_i+1) for bit 1 and (B_i,B_i+1,B_i+2) for bit 0. The bands are disjoint, and the endpoint bands are fixed by the order. In particular
```
F_0(X)−F_b(X) = (X−1)^2 Σ_(i=1)^m b_i X^B_i .
```
At X=2, F_b(2) is exactly the all-size out-star count. Subtract it from the known all-zero baseline. The result Σ b_i 8^(m+1−i) has the payload bits as base-eight digits (and one trailing zero). No first port or vertex labeling is needed. Under converse the score bands reverse and so does the payload, giving the same decoding up to reversal in the converse-merged convention.

The score histogram also independently certifies the known Hamming edit distance. Each changed interior bit contributes exactly four to histogram L¹ distance (remove two center degrees, add the two side degrees, or vice versa), while any single arc reversal changes histogram L¹ by at most four. Changing the differing panels with one arc reversal each attains the bound. This only supplies a distance certificate, not a new assertion about all shortest paths.

## Low-order star counts alone can still fail

The counts with exactly j leaves are the coefficients of F_b(1+z). For two different words, write P(t)=Σ_i (b_i−b'_i)t^(m+1−i). The star counts through s leaves agree iff P vanishes at 1 to order at least s−1, since substitution t=(1+z)^3 has simple linear term and the fixed factor z² contributes two orders. In particular the two complementary Thue–Morse words of length 2^r give a difference polynomial, up to a monomial, of
```
∏_(j=0)^(r−1) (1−t^(2^j)).
```
They agree in every star count through r+1 leaves, despite differing in all 2^r positions. This distinguishes the single **all-size** scalar from any fixed low-order star bank. It does not contradict the [principal spectral blind spot](https://github.com/eliottcassidy2000/math/commit/d25ebd558853a52b3b5a6fe3043ad0e88632eb5d), because an out-star count is not a principal spectral measurement.

Exact replay computed degrees from every literal arc and checked the base-eight decoder for all 1,023 words of length at most nine, including the length-zero control.
