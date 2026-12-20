# Sharp run penalty and exact runner-up words for the four-label carry

In the [six-state reference carry law](https://github.com/eliottcassidy2000/math/blob/3940cbcd6e90b31c8f4b84aa1caeb7b468cfef19/research/erdos-omission-four-label-binary-carry-gluing.md), let b=(1,1,4,4,1,1), w=(3,1,2,2,1,3), let J reverse coordinates, and let M_0,M_1 be the integer bit matrices. In the stationary law a word has mass b M_word w/(24·8^h). The unique maximal words are 0^h,1^h. For h≥3 the unique runner-up words are 0^(h−1)1, 01^(h−1), and their complements; for h=2 they reduce to 01,10. These exact extremizers concern the stationary law.

## A whole-run bound

With v=(8,3,2,6,2,6), one has M_0^k Jv≤(5/9)6^k v for every k≥1. At k=1 the left vector is (24,8,6,15,0,20), and at k=2 it is (96,60,24,90,0,60). Beyond k=2 coordinates one and three grow by 4, coordinates two, four and six by 6, and coordinate five stays zero. This proves the bound. Because M_1=JM_0J and Jw=w≤v/2, a word with r runs has mass at most (51/48)(3/4)^h(5/9)^r. This improves the earlier [two-switch bound](https://github.com/eliottcassidy2000/math/blob/5eb0a68670d84658aed1154f48a5971a1114f579/research/erdos-omission-four-label-sharp-holder-switch-penalty.md). Summing by the exact run count 2 binom(h−1,r−1) gives, for real q>1, an error at most log₂(1+(5/9)^q) between the order-q logarithmic pressure exponent and q log₂(4/3), with the same bounds for liminf and limsup. The lower bound uses constant prefixes.

## Exact maximizers and runners-up

Normalize each word mass by (3/4)^h. The constant words have normalized mass [6(2/3)^h+104/9]/24 at h≥2, as follows by multiplying M_0. Two-run words with one singleton have normalized mass [104/27+4(2/3)^(h−1)]/24 for h≥3; the case h=2 gives 8/27. These formulas are unchanged by interchanging the two run lengths when one of them is one, or by complementing all bits.

For a two-run word 0^a1^b with a,b≥2, putting x=2/3 gives normalized mass
```
[104/81+(26/9)x^a+4x^b]/24.
```
The formula is from the row b M_0^a and column M_1^b w. At fixed h=a+b, convexity in a puts the largest interior value at an endpoint, and the bigger of the endpoint values is at b=2 because 4>26/9. The singleton normalized numerator still exceeds that value by 64/81−(2/9)x^(h−2)>0.

For three runs, every matrix 6^(−k) M_i^k is entrywise nonincreasing for k≥2: from k=2 onwards its nonzero row vectors scale by 4 or 6 before normalization, by direct inspection of M_0 and reflection. So the normalized mass is bounded above by reducing each run length to 1 or 2. Multiplying for those eight triples (and complementing the initial bit if necessary) gives maximum 13/81 at (1,1,1). This equals the limiting singleton-run competitor but is strictly below it at every finite length. Four or more runs are bounded by (51/48)(5/9)^4<13/81. Finally the constant-word normalized mass is at least 13/27, strictly above any nonconstant word, already by the whole-run bound for r≥2. These are reference digit-model statements only.
