# Every even cycle embeds in the square-sum graph with polynomial labels

The [odd-cycle construction](https://github.com/eliottcassidy2000/math/commit/a6be082a0dbbd69c77c4cde9615bdff94456a5cd) uses a unique alternating reconstruction. For length 2m, m≥2, there is an exact even dual: **every even cycle has an induced square-sum realization with positive integer labels O(m¹²)**. The even alternating kernel is useful: one free coordinate kills chords between vertices of the same parity, while quadratic tests kill chords between opposite parities.

## Force closure before choosing the roots

On a cyclic 2m-edge string use edge roots M+a_r at edge 2r and M+a_{r−1} at edge 2r+1, with indices r modulo m. The two parities see the same multiset, so the alternating sum of the edge squares is zero for all M and a. Thus the equations x_i+x_{i+1}=(edge root)^2 have an integral solution for any integer x_0=t. Each x_{2r} is t plus a correction, and each x_{2r+1} is M²−t plus a correction. Every correction is O(Mm³+m⁵) if 0≤a_r≤4m².

Consider an interval of odd length 2l+1 in the cyclic edge string, with 1≤l≤m−2 (exactly the opposite-parity nonneighbors). Its alternating square sum equals the sum of the two endpoint labels. The coefficient vector w of the same alternating sum on the a_r values has entries in {0,±1}, and has at least two nonzero entries. In detail, starting at edge 2r, subtract the cyclic interval r−1,…,r+l−2 from r,…,r+l; for l=1 this leaves +r, +(r+1), −(r−1), and for l≥2 it leaves +(r+l−1), +(r+l), −(r−1). Starting at edge 2r+1, subtract r+1,…,r+l from r−1,…,r+l−1; this leaves +(r−1), +r, −(r+l). These three surviving indices are distinct because l≤m−2. Consequently
`Σ w_r a_r² − (Σ w_r a_r)²`
is a nonzero quadratic, with a nonzero mixed coefficient. Avoid its zeros for each such chord.

Likewise same-parity endpoints differ by an alternating sum along a nonempty proper interval of even length. The positive and negative root-index multisets are cyclic intervals of equal length, shifted by one for an even start and by two for an odd start. When m≥3 neither shift can fix a nonempty proper cyclic interval. For m=2 the odd start instead uses the negative and positive intervals starting at r−1 and r+1, which coincide mod 2: this particular repeated-root pattern would identify the two odd vertices. Handle m=2 separately using the explicit induced 4-cycle 1,3,46,35 from the [first quadrilateral proof](https://github.com/eliottcassidy2000/math/commit/6df7c437e75e19eb2704e8324c3401899b281bd1). For m≥3 the linear coefficient of M in every same-parity difference is nonzero as a polynomial in a, so avoid those linear zero sets too.

## Choose the parameters

The list contains fewer than (2m)² polynomials of total degree at most two, and in fact only m(m−2) chord polynomials and m(m−1) linear ones. Their product has total degree below 4m². The ordinary grid root bound therefore supplies a choice 0≤a_r≤4m² avoiding every zero. Take M=O(m⁶), with its constant large enough to dominate twice every quadratic chord defect. The opposite-parity chord sums then lie strictly between consecutive squares neighboring `(M+Σw_r a_r)²`. Increasing the fixed constant if needed also keeps every same-parity difference nonzero and every label positive whenever M²/4≤t≤3M²/4.

It remains to choose t. For each pair of same-parity vertices its sum is ±2t plus a constant; for any t in that interval it is positive and O(M²). There are O(M) square values in range, so this pair excludes O(M) possible t. Opposite-parity collisions of labels each exclude at most one t. The union excludes O(m²M) values, fewer than the Ω(M²) available for a sufficiently large constant in M. Thus there is a t giving distinct labels and no same-parity square chords. The largest label is O(M²)=O(m¹²).

This gives all simple cycle lengths when combined with the odd construction. It does not imply that the graph on *all* labels up to N has a Hamiltonian cycle. The distinguishing arithmetic mechanism is that the even case first balances the two entire matching multisets and then spends the free vertex coordinate avoiding chords.
