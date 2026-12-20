# Counting and profile weight give different limits on balanced dyadic seams

Among nonempty fully balanced seams of minimal dyadic depth m in the four-label omission reference law, uniform counting converges to (δ₀+δ_(3/2))/2. Weighting by the common leading inward-profile amplitude instead gives
```
(6/13) δ_1
 + (2/13) Σ_{i≥0} (2/3)^i δ_(2^(-i-1))
 + (1/39) Σ_{i≥0} (2/3)^i δ_(3/2−2^(-i-2)).
```
Thus the two accumulation ladders are visible to amplitude weighting, even though counting places all its limiting mass on their endpoints. This refines [Euler's accumulation-set theorem](https://github.com/eliottcassidy2000/math/blob/ee21199e8621f6363234d42542f142fc53e5c50c/research/euler-omission-balanced-seam-accumulation.md) using [the balanced language](https://github.com/eliottcassidy2000/math/blob/e915bf231cf9c5942b243a721bf99d82848d2654/research/erdos-omission-four-label-exactly-balanced-dyadic-seams.md).

## Exact finite weight table

For m≥5 the four families from that language have the following raw leading coefficient ratios, in units of the first family's i=0 coefficient. The sites are written in the limit as m grows with i fixed:
```
(integer part, first bit; repeat/switch word)     j           weight       limit site
(0,0; A^i B A^j B),   0≤i≤m−5               m−4−i         (2/3)^i      2^(-i−1)
(0,1; A^j B)                                m−3           3/2         1
(1,0; A^j B)                                m−3           3/2         1
(1,0; B A^i B A^j B), 0≤i≤m−6               m−5−i         (2/3)^i/6    3/2−2^(-i−2)
```
An upper index below zero means that family is empty. Here A(u,v,w)=(4u,6v,v) and B(u,v,w)=(v,4(u+w),4u), writing the updates as actions on coordinate triples. Every accepted row has u=(3/2)v and w=0. [The common leading column](https://github.com/eliottcassidy2000/math/blob/4bbe3906b09f7511f07e28174efdf2e826644691/research/euler-omission-all-dyadic-seams-universal-leading-balance.md) is (16,0,4,4,0,16) in the six-state chart. In the three-state orientation it is (16,4,0) on either last bit; hence its value on the accepted row is 28v. All other factors in the amplitude depend only on the two resolutions, not on the seam.

For the first family A^i on (4,0,0) gives (4·4^i,0,0). The next B gives v=16·4^i, and the j repeats multiply it by 6^j and set w=v/6. The terminal switch sets v to (2/3) of that value. The fourth family has the same calculation with one initial switch consuming an extra letter, since B takes (0,4,0) to (4,0,0). The two single seams enter their repeats with v=4, rather than 16, but gain one repeat relative to the first family's i=0. This proves the ratios, whose total tends to 3+3+1/2=13/2.

## Limits and rates

Appending the split digit 1 to the common prefix gives the seam. The first family begins with i+1 zeros then a long run of ones, and the fourth begins with 0 then i+1 ones then a long run of zeros (following its integer part 1). Summing binary series gives the table's limit sites. In each of the four rows the finite sites differ from the table's limit by O(2^(-m)), uniformly over the displayed i. Normalizing the truncated geometric weights therefore gives the asserted weighted limit with Wasserstein-1 error O((2/3)^m). In particular the limit has an atom at 1 of weight 6/13 but no atoms at either accumulation endpoint.

For counting, the first and fourth families each have m+O(1) seams. Their total distances from their respective endpoints 0 and 3/2 are bounded by geometric sums, uniformly in m. The remaining two seams contribute O(1) total distance. Dividing by 2m−7 gives Wasserstein-1 error O(1/m), sharp in order because the two single seams stay a fixed distance from {0,3/2}.

These are distributions of seams in the reference digit law only. In particular the weighted statement does not use the full fine-scale mass, which can also contain an origin profile, or make a claim about unrestricted #600/#1033.
