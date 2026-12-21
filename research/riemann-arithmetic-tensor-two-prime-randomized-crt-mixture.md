# Two-prime randomized minimax uses all three nontrivial orders

Contrast the [prime-power renewal](https://github.com/eliottcassidy2000/math/blob/2091d1d8010b3aee3aba0119a566dfd4158fef9a/research/riemann-arithmetic-tensor-prime-power-randomized-renewal.md) with a cyclic clock C_(pq) for distinct odd primes p<q. At every integral mass m>=3 the unique optimal unit-symmetrized one-outlier distribution uses **all three** orders p,q,pq. For fixed p and m and q growing, its value approaches ln(m/(m−1)) **from below**, with an inverse-q correction; the prime-power sequence approaches the same limit from above.

Use equal expected single-frequency costs. As in the [prime-square comparison](https://github.com/eliottcassidy2000/math/blob/ef3b7f8e8864bf1c1e3f36b34994fe1cb71599ba/research/arithmetic-tensor-prime-square-randomized-minimax.md), the scalar one-outlier result lets us restrict the convex game to one-outlier splits and symmetrize by units. Let A,B,C be the primitive mean costs for root orders p,q,pq, respectively, and t=m−1. They are ln(t+1)−ln(Phi_n(−t))/phi(n) for n=p,q,pq, with a positive real cyclotomic value. For later use write c=ln((t+1)/t). The prime means satisfy A>=B>c by the decreasing logarithmic derivative average on the intervals [1,p] and [1,q]. For the product,
```
C = c − ln[(1+t^(-pq))(1+t^(-1))/((1+t^(-p))(1+t^(-q)))] / ((p−1)(q−1)).
```
In particular C<c: the numerator inside the logarithm is larger than the denominator, already because t^(-1)>t^(-p)+t^(-q)+t^(-(p+q)) for t>=2 and p,q>=3.

Order the separation and frequency classes by p,q,pq. Evaluation of a primitive frequency on a unit-symmetrized separation yields the corresponding common order, producing the symmetric matrix
```
[A  0  A]
[0  B  B]
[A  B  C].
```
If all three rows pay V for probabilities x,y,z in the displayed order, the first two rows force
```
x=1−V/B,  y=1−V/A,  z=V(1/A+1/B)−1.
```
At V=AB/(A+B) the third row pays 2V; at V=B it pays B+(C−B)B/A<B. Hence the unique linear intersection is strictly between those values and all three probabilities are positive. With eta=B−C, the resulting value and its difference from B are
```
V = (A+eta)/(A/B+eta(1/A+1/B)),
B−V = (B eta/A)/(A/B+eta(1/A+1/B)).
```
Symmetry again makes the same positive vector an equalizing dual certificate. Positivity makes every row tight at any optimum, proving uniqueness in the stated symmetrized model. At mass two all three mean costs are ln 2 and the pure order-pq class suffices.

Finally with p,m fixed, B−c is exponentially small in q, whereas
```
eta ~ ln((1+t^(-1))/(1+t^(-p)))/((p−1)q).
```
Thus
```
c−V ~ (c/A)^2 · ln((1+t^(-1))/(1+t^(-p)))/((p−1)q).
```
The order-p weight falls to zero at this scale; the order-q and pq weights tend to 1−c/A and c/A, respectively. This is a contrast in the formal randomized game, not a deterministic replacement or a claim about prime comparisons.
