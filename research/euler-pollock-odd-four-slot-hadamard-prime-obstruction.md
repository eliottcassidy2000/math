# A Hadamard dictionary for odd four-slot tetrahedral corrections

Extend [the four-slot parity law](https://github.com/eliottcassidy2000/math/blob/40470bfa6e934a54a739118b31ac0e960044b7b4/research/hadamard-pollock-four-slot-even-spectrum-and-parity-law.md) by using three marked axes as coordinates. The following encodes every odd correction exactly. It also explains why a common-axis chart cannot give any prime correction, even though fully three-axis exchanges give 7 and 11.

Use a common half-integral center s and a signed triple of odd integers (A,B,C). The four indices are

    s+(A+B+C)/2, s+(A−B−C)/2,
    s+(−A+B−C)/2, s+(−A−B+C)/2.

The four have common parity, and they are distinct iff |A|,|B|,|C| are pairwise distinct. All can be made positive by a common integer translation. Their first moment is 4s and second is 4s²+A²+B²+C². The signed tetrahedral correction between two such tuples with equal first and second moments is (ABC−A'B'C')/2. Indeed the signed centered offsets cube-sum to 3ABC, while equal lower moments cancel in T(n)=n(n+1)(n+2)/6. Conversely an odd correction has an all-even tuple and an all-odd tuple by the linked parity law. Their common sum is 2 mod 4 (compare squares mod 8), so the center is a half-integer. Applying the inverse four-by-four Hadamard matrix gives odd axis coordinates and recovers the displayed form. Thus odd corrections are exactly the odd half-differences of products of signed odd triples of equal squared norm, subject to the distinct-absolute-values condition.

**No prime can occur with a shared absolute axis.** Permute coordinates and flip two signs if necessary so A=A'>0, keeping each product unchanged. Put u=(B+C)/2, v=(B−C)/2, and use primes on the second pair. Equal squared norms give
```
(ABC−A'B'C')/2 = A(u²−u'²) = A(v'²−v²).
```
If the correction is a positive odd prime P, then A is either 1 or P. For a difference of two integer squares to equal P the two absolute roots must be (P+1)/2 and (P−1)/2, since their sum and difference are positive factors of P. For a difference of squares equal to 1 those roots must be 1 and 0. Applying this to both equalities, |u| and |v| are those same two roots in opposite order. Thus {|B|,|C|} is {P,1} in the first case and {1,1} in the second. Either way an absolute axis repeats. The same proof excludes correction 1 in a common-axis chart.

In fact a sign flip on one axis gives correction |ABC|, so every product of three distinct positive odd factors is attained. This includes every odd multiple of 3 from 15 onward (take axes 1,3,M/3). Prime corrections are genuinely outside that axis-retaining mechanism. A finite equal-moment search gives the correction 7 at (8,28,80,110) versus (1,49,61,115). The same search gives correction 11 at (4,18,48,84) versus (1,25,43,85). These are fixed-moment exchange results, not Pollock coverage.
