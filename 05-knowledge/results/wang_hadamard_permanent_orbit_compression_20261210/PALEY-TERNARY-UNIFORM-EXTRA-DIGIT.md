# A uniform extra defining-prime digit for ternary Paley I

For every odd e≥3, the normalized Paley type-I Hadamard H of order 3^e+1 satisfies

    per(H) ≡ −1 mod 3^((e+3)/2).

This replaces the ten finite permanence checks behind the [order-244 fourth digit](PALEY-TERNARY-CRITICAL-QUOTIENT.md) by a uniform argument for all ternary extension degrees in the family. It does not prove Wang's conjecture for all Hadamards. The modulus is already sharp for e=3.

## 1. Perturbations of a translation-invariant permanent

Let T be a group of order 3^j acting regularly on the row/column indices; let M and E be integer matrices invariant under simultaneous translation. Write P_t for the coefficient of z^t in per(M+zE). It is a signed weighted sum over permutations with t rows marked as using E. For t>0, fixing one of the marked rows, then using transitivity, gives

    t P_t = 3^j R_t,

where R_t is the sum restricted to a specified row being marked. Thus 3^t P_t is divisible by 3^(j+t−v₃(t)), and t−v₃(t)≥1. In particular

    per(M+3E) ≡ per(M) mod 3^(j+1).

This works for any invariant integer lift of the same mod-3 matrix. The marked variable here measures the *perturbation*, not the total number of non-diagonal entries.

## 2. The critical quotient is an integer triangle blow-up

Use the notation of the [trace-line formula](ELEMENTARY-ABELIAN-LIFT-PALEY.md). For a subspace U of critical codimension j=(e+1)/2, its quotient W=F_(3^e)/U has 3^j points. The skew symbol S(a)=Σ_(x∈a+U)χ(x) reduces to L(a) mod 3 for a linear form L:W→F₃, by the trace-line formula with unit prefactor. Replace S by the representative s of L in {0,1,−1}; this is odd and yields a translation-invariant integer skew matrix B₀(a,b)=s(b−a). Step 1 permits this replacement in per(I+B) mod 3^(j+1).

If L=0 then B₀=0. Otherwise B₀ is the blow-up of the directed triangle, with M=3^(j−1) vertices in each of three fibers and weights 0 within fibers, +1 forward around the triangle and −1 backward. In particular B₀ has an integral rank-two factorization: assign to the three types the vectors (1,0),(0,1),(−1,−1), respectively, and take the determinant pairing of the assigned row and column vectors.

## 3. Only degrees 2, 4 and 6 need a fiber count

Every k-row square submatrix of B₀ has permanent divisible by 3^max(0,ceil((k−4)/3)). In fact for any integral rank-two factorization expand the permanent by choosing a summand of the pairing in each row. If a rows choose the first summand and k−a the second, the column assignments contribute a!(k−a)! times an integer. Its 3-adic order is at least floor(a/3)+floor((k−a)/3)≥ceil((k−4)/3).

Write C_k for the degree-k coefficient of per(I+zB₀). It is the sum over k-row principal permanents of B₀. Mark one chosen row and use simultaneous translation again, giving k C_k=3^j D_k, where D_k is the same sum restricted to contain row 0. All odd C_k vanish by skew symmetry. For even k≥8 the rank bound is at least 1+v₃(k): this is immediate for v₃(k)=0 or 1 (in the second case k≥12), and for s=v₃(k)≥2 use k≥2·3^s. Hence C_k≡0 mod 3^(j+1) at every such degree.

For k=2,4,6, group the principal submatrices by their three fiber occupancies. An occupancy greater than k/2 gives zero. A chosen fiber of size h>0 carries a factor binom(M,h), of order j−1−v₃(h) for 1≤h≤M. This follows from binom(M,h)=M/h·binom(M−1,h−1) and the latter binomial being a 3-adic unit (its base-three digits are bounded by those of M−1).

* For k=2, the occupancy pattern is (1,1,0). Each of the three fiber pairs gives the same contribution, of combined valuation 2(j−1)+1≥j+1.
* For k=4, the two-fiber pattern (2,2,0) has the same lower bound by the pair symmetry. The three-fiber pattern (2,1,1) has valuation at least 3(j−1)≥j+1.
* For k=6, the two-fiber pattern is (3,3,0). Its block permanent is −(3!)²; including the three equal pairs gives order 2(j−2)+2+1≥j+1. The three-fiber patterns are (2,2,2), with order at least 3(j−1), and (3,2,1), with order at least 3j−4 from binomials and one more from integral rank two. Both bounds are at least j+1 for j≥2.

Thus per(I+B₀) and therefore per(I+B) are 1 modulo 3^(j+1).

## 4. From the quotients to the Hadamard

Apply the [filtered subgroup inversion](ELEMENTARY-ABELIAN-LIFT-PALEY.md) at r=(e+3)/2. At the top codimension j=r−1 the fixed weight is minus the quotient in Steps 2–3, since infinity is fixed and the finite block has odd size. In smaller codimension i≤r−2 the [marked-entrance estimate](PALEY-MARKED-ORBIT-HALF-LIFT.md) already puts the fixed weight at −1 modulo 3^(i+1). The filtered coefficient on that stratum has order at least binom(r−i,2)≥r−i−1, so the error vanishes at precision r. The coefficients sum to one, proving the stated congruence.

The perturbation theorem also applies to the unresolved 81-row line quotient at order 244: its permanent modulo 243 depends only on its mod-3 skew symbol, but the latter need not be linear. That last distinction matters: the triangle proof cannot be used for the fifth digit. The [seminar's examples of separating a defect from shared structure](https://app.slack.com/archives/C0CR5PHT4LR/p1796894794540159) and [peeling independent phase blocks before using a global bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796894860591069) suggested changing the marked quantity and splitting off the triangle fibers.
