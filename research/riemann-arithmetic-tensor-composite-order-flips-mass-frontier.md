# Composite order makes the two-half frontier change with mass

The [prime clock has the same Pareto distances at every integral mass](https://github.com/eliottcassidy2000/math/blob/834ad794df2df0e01dcc17c235d5725d5b3bdf7e/research/riemann-arithmetic-tensor-two-orbit-all-mass-prime-frontier.md), and [the one-outlier restriction extends to odd abelian groups](https://github.com/eliottcassidy2000/math/blob/6f22e25a94fa03cb739516addaeaac745b82db5c/research/littlewood-arithmetic-tensor-mirror-halves-all-mass-pareto.md). But the second result does not transfer the first: on **C21** with two sign-complementary half-systems and omissions of absolute marks 1 and 2 on different halves, the whole split frontier is **{7} at mass two** and **{5,7,10} at mass three**, using unsigned distance. The halves can be made cycles of a formal character permutation; this is not a claim for the distinct orbits of doubling on C21.

For a one-outlier distance d of order q, a full half-system has cost
```
C_q = (21/(2q)) ln(m^q/((m−1)^q+1)).
```
Indeed each q-th root occurs 21/q times in all the values of the character on d; the absolute product on either half is the square root of the full product. Each omitted edge subtracts −(1/2)ln|(m−1+exp(2pi i kd/21))/m|². Thus the full-half baseline depends on q, unlike the prime case.

At mass two, d=7 has order 3 and both costs are 6 ln 2. The order-7 distances have costs at least 9 ln 2+ln sin(pi/14), which is larger since sin(pi/14)>1/8. The order-21 distances have costs at least 10 ln 2+ln sin(pi/42), larger since sin(pi/42)>1/16. The sine inequalities follow respectively from the chord bound and sin x>=x−x³/6.

At mass three the two costs for d=7 both equal 3 ln 3. For an order-q candidate, beating that cost on a given shore is equivalent to
```
5+4 cos(2pi j/21) < K_q,   j=|kd|_21,
K_7=129^3/3^13,  K_21=(2^21+1)/3^13.
```
The strict comparisons 1.08<K_21<K_7<1.36 follow by integer arithmetic. These are bracketed by
```
5−4 cos(pi/21) < 1.08,
5−4 cos(pi/7)  > 1.36.
```
The first follows from cos x>=1−x²/2; the second from cos(pi/7)<0.91 via the quartic cosine upper bound. Therefore both thresholds are passed precisely at j=10, not at j<=9. That phase appears in the first shore only for d=10, and in the second only for d=5. Each wins on its own shore but loses on the other against d=7. All other distances are dominated by d=7. The one-outlier restriction applies at size 21, so this is the full split frontier, not an artifact of restricting the support.

This shows exactly what the prime reduction had used implicitly: the centered residues are the complete cost order only after fixing additive order. The low-order seven-step direction wins both caps at mass two, but cannot keep either extreme after the mass increases.
