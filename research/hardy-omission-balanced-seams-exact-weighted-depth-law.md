# Exact weighted depth law of the balanced dyadic seams

[Kaczynski's regular language](https://github.com/eliottcassidy2000/math/blob/e915bf231cf9c5942b243a721bf99d82848d2654/research/erdos-omission-four-label-exactly-balanced-dyadic-seams.md) counts nonempty balanced seams by their minimal dyadic depth. Weighting them by their leading *inward* mass at a common number of extra levels gives a different, exactly soluble statistic.

Orient the common-prefix row by its last bit and write it as (u,v,w). At a nonempty balanced row u=3v/2 and w=0. [Euler's common leading column](https://github.com/eliottcassidy2000/math/blob/4bbe3906b09f7511f07e28174efdf2e826644691/research/euler-omission-all-dyadic-seams-universal-leading-balance.md) is (16,4,0) in either compressed orientation. The leading amplitude at fixed extra depth is therefore proportional to v/8^m, where m is the minimal seam depth, with a universal factor independent of the seam. Write W=v/8^m. Exclude the integer seam and the equal-but-empty case.
```
start & word          depth m     W
(0,0) A^i B A^j B    i+j+4       (1/384) (1/2)^i (3/4)^j
(0,1) A^j B          j+3         (1/192) (3/4)^j
(1,0) A^j B          j+3         (1/192) (3/4)^j
(1,0) B A^i B A^j B  i+j+5       (1/3072)(1/2)^i (3/4)^j
```
Here i>=0 and j>=1. Total W is 25/512. Thus the four families have normalized masses (8,8,8,1)/25. Conditionally on a family, j is geometric with parameter 1/4 on the positive integers; when present, i is independent and geometric with parameter 1/2 on the nonnegative integers. The weighted mean minimal depth is 194/25.

At a fixed large depth instead, the limiting family proportions are (6,3,3,1)/13. The total W at depth m is asymptotic to (13/243)(3/4)^m. This separates averaging by weight across the whole atlas from conditioning on one refinement rung. The weighted statistic also depends on how the zoom is aligned: at a common *absolute* fine depth rather than a common number of extra levels, the amplitude is proportional to v/6^m. The corresponding sum over all balanced dyadic points diverges, since in each short family that weight is constant as j grows.

Proof: the known repeat map multiplies pure u by 4 and multiplies v by 6, while resetting w/v to 1/6 when v>0. The first switch from a pure-u row (U,0,0) gives (0,4U,4U). The terminal switch after a repeat therefore changes the v coordinate by factor 2/3. The pure-u starts are (4,0,0) for the first family and the same row after the extra opening switch in the fourth; both short families start their last repeat run at v=4. Substitution gives the table. Geometric sums yield the totals and mean. At fixed depth, the first-family geometric sum in i has ratio 2/3 after factoring out (3/4)^m. Its coefficient is 2/81, those of the short families are 1/81 each, and the fourth gives 1/243. For the absolute-depth comparison, (3/4)^(k) with extra k equals (3/4)^(m+k)(4/3)^m; multiplying W by (4/3)^m gives v/6^m as claimed.

Exhaustive exact-integer replay of the accepted rows through m=16 checked 98,301 marked candidate prefixes. This is a weighted observable of the shared omission digit law, not a bound on either unrestricted Erdős problem.
