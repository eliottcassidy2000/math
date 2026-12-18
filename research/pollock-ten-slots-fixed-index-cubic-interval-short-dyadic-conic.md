# Ten tetrahedra fill cubic-size intervals at one total index

For sufficiently large H=2^k, one common total shifted index sum 6H+O(H^(3/4)) gives a consecutive interval of H³−O(H^(9/4)) integers, each a sum of **ten strictly positive tetrahedral numbers**. Repeats are allowed and the square moment is not fixed. Varying one center also yields all sufficiently large prescribed targets with ten terms. The latter is weaker in slot count than Watson's classical eight-term theorem; the new assertion is the explicit first-moment interval and short dyadic lift. Compare the stronger two-fixed-moment requirement in [the 15-slot construction](https://github.com/eliottcassidy2000/math/blob/a4c3fd9c152112257ed02be3d865a452be3e9e1c/research/pollock-fifteen-slot-fixed-moment-cubic-interval.md).

## Short dyadic triangular pair

Let T(t)=t(t+1)/2. For every r mod 4H we construct t,w≥0 with T(t)+T(w)≡r mod 4H and t,w=O(H^(3/4)). Equivalently find positive odd x=2t+1,y=2w+1 with x²+y²≡8r+2 mod 32H.

Write n=k+5, l=ceil(n/2), E=2^l, q=2^(n-l-1), J=ceil(2√q)+8. Choose odd A between ceil(√q) and ceil(√q)+7, with A≡1 mod 8 for r even and A≡3 mod 8 for r odd. Then (4r+1)/((A²+1)/2) is 1 mod 8, so take an odd square root y₀ modulo E, and x₀≡Ay₀ mod E, both between 1 and E−1. Their squared sum equals 8r+2 modulo 2E. For x=x₀+EU,y=y₀+EV the squared-lift terms vanish modulo 32H. The remaining condition is
```
AU+V ≡ y₀^(-1)·(8r+2−x₀²−y₀²)/(2E) mod q.
```
Here q divides E; y₀ is a unit. The intervals AU+[0,J] for 0≤U≤J overlap or meet since J≥A−1, and their span exceeds q−1. Choose both U,V in [0,J]. This bounds t,w by M=(J+1)E/2=O(H^(3/4)). An integer replay checked all 262,112 residues for H=2³ through 2¹⁵.

## Interval and overlap

Write F(x)=(x³−x)/6. Use three pairs H±v_i and two pairs h−t,h+1+t; h−w,h+1+w. Fix h≥M+2. Their fixed sum is 6H+4h+2. Their tetrahedral sum is
```
A₀+Hb+(2h+1)a,
A₀=6F(H)+2F(h)+2F(h+1),
b=Σ v_i², a=T(t)+T(w).
```
For every n between (2h+1)M(M+1) and H(H−2)², choose a via the short-conic lemma so (2h+1)a≡n−H mod 4H. Then b=(n−(2h+1)a)/H is nonnegative, 1 mod 4, and at most (H−2)². The Gauss–Legendre theorem provides three squares with |v_i|≤H−2. Thus all ten shifted indices are at least 2 and the value is A₀+n. Taking h=M+2 gives the stated width and total index.

For prescribed targets let h range from M+2 through 3H. Consecutive bases differ by O(H²) and the lower-endpoint extra changes by O(H^(3/2)), whereas all interval widths are H³−O(H^(5/2)). The intervals therefore overlap for large H. The first start is H³+o(H³), and the last end is 20H³+O(H²). This overlaps the next dyadic block, whose first start is 8H³+o(H³). Neither this nor the [five-slot modular-height result](https://github.com/eliottcassidy2000/math/blob/7276ee092d9a83fc99f497d21a6d77f7f35dc5f3/research/pollock-petersen-two-rails-fixed-height-square-root-dyadic.md) reaches exact equality in five slots.
