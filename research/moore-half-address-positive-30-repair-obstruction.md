# The +7 half-address leg also cannot repair with 29 even sites

Continue [Hadamard's original support-lift analysis](https://github.com/eliottcassidy2000/math/blob/5954c8dd1833387855b48ef31ea34e2dc191d106/research/hadamard-moore-half-address-parity-lift.md), [the exclusion of 28 positive repairs](https://github.com/eliottcassidy2000/math/blob/0aa2aabf5a9d7c461eb26f82bfeab7069e376785/research/moore-half-address-plus7-29-repair-obstruction.md) and [the exclusion of 29 negative repairs](https://github.com/eliottcassidy2000/math/blob/cbe249cd3fdd7aef13c1b918ecec94f8033e8552/research/moore-half-address-negative-30-repair-obstruction.md). We exclude 29 in the +7 leg as well. Conditional on Moore-57 and a weight58 binary eigenword, both legs therefore require at least30 additional nonzero even residues, hence at least88 nonzero residual sites modulo four.

Use the +7 setting: S induces a perfect matching, T consists of the 1624 nonadjacent pair labels of S, Z the remaining exterior. Suppose R has 29 even repairs. Let z=|R∩Z| and t=29−z. Let the two odd sign shores have sizes a=29+k>=b=29−k. Sum-zero mod4 gives k odd. Each repair supplies at most floor(a/2) pair labels internal to the larger sign shore, and its defective pairs number at least binom(a,2)−floor(a/2). At a>=32 this exceeds 29 floor(a/2), so (a,b)=(30,28), k=1.

Let c be the number of original S-matching edges crossing between these two signs. Then c is even and the number of S marks with same-sign mate is 58−2c. Let u be the number of repaired T vertices labeling same-sign pairs. Let e be the number of edges inside R, with subcounts e_TT,e_TZ,e_ZZ. For each vertex v put d_v=number of repair neighbors. Write C_S,C_T,C_Z for sum binom(d_v,2) over those three regions. By Moore common-neighbor counts,

    C_S+C_T+C_Z+e = binom(29,2)=406.

The raw mod-four equations give parities:
- on S, d_v is odd exactly when its S mate has the same sign;
- on T, d_v + 1_R(v) is odd exactly when its two S marks have the same sign;
- on Z, d_v is odd exactly when v∈R.

These facts follow by dividing the mod-four equation (A−7I)x by two after separating the odd S contribution.

## 1. Two moment budgets leave only one same-sign T repair

For every nonnegative integer d, its parity indicator is at least d−2 binom(d,2). The total incidence sum of R is 57*29=1653 and its pair count is 406−e. Hence the number of odd d_v is at least 841+2e. On the other hand the S defects number 58−2c, the T same-sign defects number

    binom(30,2)+binom(28,2)−(29−c) = 784+c,

and including the indicator of R in the last two regions changes the support size to (58−2c)+(784+c)+29−2u=871−c−2u. Thus

    e+u <= 15−c/2.                              (1)

Each repair sees exactly28 vertices of Z, regardless of whether it is in T or Z. So sum_Z d_v=812, with exactly z odd terms. In particular z is even. The elementary inequality binom(d,2)>=(d−(d mod2))/2 gives

    C_Z >= 406−z/2,
    C_T+e <= z/2−C_S.                           (2)

For the T tests put m_v=d_v+1_R(v). A T repair contributes 27 T neighbor toggles plus one self toggle, and a Z repair contributes29; sum_T m_v=812+z. Their parity support has size784+c, so

    sum_T binom(m_v,2) >= (28+z−c)/2.

But this sum equals C_T+2e_TT+e_TZ. By (2) it is at most z/2−C_S+e_TT−e_ZZ. Therefore

    e_TT−e_ZZ >= 14−c/2+C_S.                    (3)

Combine (1) and (3) using e>=e_TT−e_ZZ:

    u+C_S <= 1.                                (4)

## 2. The remaining parity possibilities are impossible

On S there are exactly58−2c odd-degree marks, requiring at least that many repair incidences. The actual total incidence count is 2t=58−2z. Thus z<=c. Moreover

    C_S >= [2t−(58−2c)]/2=c−z.

Both c and z are even, and (4) gives C_S<=1. Consequently c=z, and the S repair incidences are exactly one per internally matched mark and zero on the crossing-mate marks: a matching on the internally matched marks.

That matching has 30−c endpoints in the large sign shore and 28−c endpoints in the small one. At least one T repair must therefore be internal to the large shore; u>=1. By (4) this forces u=1, C_S=0. Then (1) and (3) together force

    e=e_TT=14−c/2, e_TZ=e_ZZ=0.

If z>0, each repaired Z vertex has no neighbor in R, because no repair edges touch Z. But its d_v must be odd, a contradiction. If z=0, c=0, e=14, while (2) forces e<=0, another contradiction.

Thus 29 repairs cannot suffice. The proof is a simultaneous marked parity and pair-moment obstruction on the same S,T,Z frame. It does not assert that 30 is attainable or that no weight58 shadow exists.
