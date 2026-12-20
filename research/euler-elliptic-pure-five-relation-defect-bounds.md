# Joint defect inequalities for the marked pure-five sector

On the 155 odd-order points of the [level-11 tournament](https://github.com/eliottcassidy2000/math/blob/578723bbf8e0b13232d9e418dddf6ebeade3c5dd/research/euler-elliptic-doubling-frobenius-translation-tradeoff.md), retain exact Frobenius symmetry and any translation subgroup H. The following counts concern only pure-C5 half-differences, not the [joint frontier over all displacements](https://github.com/eliottcassidy2000/math/blob/766fdfbe0ce2c4204466f86704c862cd164a4277/research/elliptic-level11-joint-doubling-tripling-frontier.md).

## A uniform relation inequality

Consider the records with 5-midpoint zero and arbitrary 31-midpoint. Along them the signed relation [3]^2=[2]^8 up to Frobenius makes the tournament signs at the two endpoints opposite. For any starting unordered pair in those records, at least one of the ten steps along the two compared paths is defective. Summing over the records and using that both operations permute them gives
```
8 D_2^{(0,5)} + 2 D_3^{(0,5)} ≥ #records.
```
Here these D's count only pure-C5 half-differences whose 5-midpoint is zero in the translation quotient. They count quotient records; multiply both sides by |H| to recover physical pairs. If the quotient retains the 31-midpoint, #records=62; otherwise it is 2.

To check the relation, on C31 after modding out by Frobenius, 2^8 and 3² have exponents 32≡2 and 2 modulo 10. On C5, 2^8=1 while 3²=−1. The midpoint condition removes exactly the resulting sign conflict in the 5-midpoint. A second, symmetric comparison uses [2]^2 and [3]^8, since 8≡8 modulo 10 and −1 versus +1 on C5. It gives 2 D_2^{(0,5)}+8 D_3^{(0,5)}≥#records. These inequalities hold with exact Frobenius symmetry and any H, but do not by themselves classify the joint frontier.
