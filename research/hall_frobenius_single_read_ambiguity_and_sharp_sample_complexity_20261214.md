# How much Frobenius survives one unmarked factorization?

Use the [signed-cycle factorization law and mean inverse](https://github.com/eliottcassidy2000/math/blob/8c626077a7544d289bc6145220a3e0192b0c98bb/research/hall_signed_frobenius_factorization_tomography_20261214.md) on a d-sheet base. We quantify both the exact one-read ambiguity among arbitrary base cycle types and the number of independent signed fields needed to remove it.

## Exact one-read fiber and its maximal entropy

Write N_j for the number of upstairs factors of degree j. Such a histogram with weighted size 2d is possible iff all odd-indexed N_j are even. Indeed let b_j count base j-cycles with negative XOR. For each j one may choose independently
```
0<=b_j<=N_(2j),     b_j≡N_(2j) mod 2 .
```
The number of positive base j-cycles is a_j=(N_j−b_(j/2))/2, with a nonexistent index interpreted as zero. Then m_j=a_j+b_j and the total base degree is d automatically. Distinct b give distinct m: for fixed N and m, recover b recursively from the odd sites along each doubling chain. Thus the fiber has exactly
```
product_j (1+floor(N_(2j)/2))
```
base types in the full symmetric action. A fixed smaller Galois group may exclude some of them.

Let F_d be the largest such fiber. Set S=sum_(k>=1) log²(1+1/k), a convergent numerical constant. Then
```
log F_d ~ sqrt(S d).
```
To prove this, put c_j=floor(N_(2j)/2). The largest product is obtained by optimizing sum log(1+c_j) subject to sum j c_j≤floor(d/2); any unused upstairs degree is filled by linear factors in pairs. The kth increment at site j has reward a_k=log(1+1/k) and cost j. The increment rewards decrease with k, so thresholding at a_k/j≥λ is a valid prefix at each site. Its total cost is (S/2+o(1))/λ² and reward (S+o(1))/λ as λ→0: sum over k and use floor(a_k/λ) for the number of sites admitting the kth increment. Both limits follow by dominated convergence using the summable a_k², since floor(x)(floor(x)+1)≤2x² for x≥1. For the upper bound, with budget B=floor(d/2), use the Lagrange bound λB+sum_(j,k)(a_k−λ j)_+=λB+(S/2+o(1))/λ. Choose λ=sqrt(S/(2B)); for the lower bound use a fixed factor 1+ε larger and then let ε decrease. This gives the sharp constant.

## Sharp number of independent reads

For failure probability δ in (0,1/8), the worst-case number of independent signed observations needed to recover the entire base type in the full symmetric action is
```
Theta(d log(1/δ)).
```
The upper bound holds for every top group. In a single sample N_j is a sum of Bernoulli contributions with ranges two (from m_j cycles) and one (from m_(j/2) cycles). The sum of squared ranges is at most 6d/j. For t samples, Hoeffding bounds the probability of a mean error greater than 1/5 by 2 exp(−c t j/d). Summing over j is a geometric sum, not d times the j=1 error. Once all means are within 1/5, the doubling inverse in the cited note errs by less than 2/5 in every coordinate and nearest-integer rounding succeeds. This costs O(d log(1/δ)) without an extra log d.

For a matching lower bound, take m_1,m_2 each comparable to d with m_1+2m_2=d, and compare with (m_1−2,m_2+1). There are no higher base cycles. The full histogram is equivalent in both models to the two independent statistics N_1/2~Bin(m_1,1/2) and N_4~Bin(m_2,1/2), because the remaining N_2 is fixed by total degree. With the convention H²(P,Q)=1−Σ√(PQ), changing a binomial size by one changes squared Hellinger distance by O(1/d). One elementary bound compares Bin(k,1/2) with its unit translate: at site j the difference divided by the sum is (k+1−2j)/(k+1), and their sum is twice Bin(k+1,1/2). Therefore sum (P−Q)²/(P+Q)=2/(k+1). By convexity the mixture of P with its translate, namely Bin(k+1,1/2), is as close to P up to the same constant. The triangle inequality handles a size change of two. The affinity of one full read is thus at least 1−C/d. For t independent reads it is at least (1−C/d)^t. The equal-prior testing error is at least one fourth of the squared affinity by Cauchy–Schwarz relating affinity to total variation. Error δ therefore forces t=Ω(d log(1/δ)).

These are independent sign-bank observations conditioned on the top cycle type (or the corresponding Chebotarev experiment), not independent samples across arbitrary prime ranges. The symmetric action permits all tested pairs; a smaller G can have fewer plausible types and a smaller sample cost.
