# Delayed carry chains improve odd-power energy exponent to 516^(1/4)

2026-12-25. Extends the [affine exponent deck and six-child bound](https://github.com/eliottcassidy2000/math/commit/5eeb26deae4091f8930d5abb3b8d4686b5da0ee6) and Hadamard's two-block delayed cross-energy lemma (Slack message 1798208350.663589). This is a finite modular bound.

Use signed-digit rail R_L, with difference digit d in {-1,0,1}, multiplicities w(0)=2,w(±1)=1. In cross energy of R_l and uR_l, v2(u−1)=3j+1 (j≥1), compare their difference words d,d'. At each digit i, Δ_i=d'_i−d_i is uniquely determined mod8 by the prior comparison; specifically Δ_i depends only on d through i−j. At i=s+j it is z±2d_s mod8, where z depends only on earlier d's (and fixed target offset). This is the delayed carry lemma from Hadamard; it also follows by multiplying the difference equation by 9^(i+1)/8^i and observing that multiplication by u−1 first reaches digit s+j at unit ±2 mod8. The earlier Δ digits are unique representatives in [-2,2] if they exist. In an affine equality of sums instead of differences, a fixed target just changes the earlier offset.

Define functions on Z/8:
F_1(D)=Σ_d w(d)w(d+D),
F_(t+1)(D)=max_z Σ_d w(d)w(d+D) F_t(z+2d).
Here w is zero away from {0,±1}. The sign −2 instead of +2 gives the same max, by symmetry. Exact evaluation:
```
t   F_t(0)   F_t(±1)   F_t(±2)   others
1      6          4          1        0
2     26         16          6        0
3    116         64         26        0
4    516        284        116        0
```
A t-by-j rectangle of delayed positions (t successive j-digit blocks) has weighted solution count ≤F_t(0)^j for t=1..4. For a partial final block, replace the chains at missing positions by their actual shorter lengths. Proof: sum last block in reverse order, giving F_1(Δ_i) factors. Since each target depends only on its source and earlier digits, sum the preceding block backwards, bounding the source-target factor by F_2(Δ_i). No factor with earlier index depends on this source. Iterate to F_t. This argument does not assume the offsets independent, and works for arbitrary already fixed lower digits. In particular four blocks cost at most 516^j, rather than 26^(2j)=676^j. A length r<4j window consists of at most j chains of lengths 0..4, and costs ≤ λ^r(6/λ)^j where λ=516^(1/4)=4.766092..., by the four-row table.

Transfer to the exponent energy as in Hadamard: an ordered product relation y1 y2=y3 y4, y=2h−5, whose first noncommon digit is j, has each same-sign pair mixed at that digit (balance mod 8), so its internal coefficient ratio has v2(u−1)=3j+1. When lifting a depth K prefix by l≤K digits the odd-coordinate product linearizes, since the quadratic tail is divisible by the working modulus. Cauchy–Schwarz between the two weighted sum distributions gives the cross-energy bound above for compatible lifts. Same prefix through digit j costs O(2^j), and each remaining digit admits at most 6 choices from the elementary child bound.

If j>k/4, common prefix alone bounds their total by O(6^k 3^(−k/4)), whose exponential base 6/3^(1/4)<λ. For j≤k/4, first reach depth 2j at cost O(12^j). Lift 2j more digits at cost 26^j, reaching depth 4j. Now use length 4j blocks (allowed since current depth ≥4j), and a final partial block. Total for this j is at most
O(312^j λ^(k−4j) (6/λ)^j)
= O(λ^k (1872/λ^5)^j).
The ratio 1872/λ^5≈0.7612<1. Sum over j, add the all-equal terms (2^(k−1)), and conclude
**E_k = O((516^(1/4))^k)** uniformly in both good base classes.
This improves √26=5.099 to 4.76609, still above the Sidon-scale base 4.

The max-state recursion extends beyond four rows, with F_t(0) values 2296,10216,45456,202256,...; merely taking t-th roots is NOT yet a global energy exponent, because longer linearization windows need a longer prepaid prefix. An adaptive packing of windows is the next optimization. No conclusion about a particular positive integer's forward orbit follows.
