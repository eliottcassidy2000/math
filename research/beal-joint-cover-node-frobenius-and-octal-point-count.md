# Exact mod-8 point count for the joint Beal reading

For the [two marked readings of the Beal cover](https://github.com/eliottcassidy2000/math/blob/6562723d9b717a22df00dc4ef43da073f2a550ce/research/beal-order-three-number-ledger-and-two-cover-mirror.md), let C be the bidegree (4,2) curve (1+d)^4(x−1)^2+64d(1−d)^2x=0 in P¹×P¹. It is the curve of compatible reports, not the original degree-twelve cover or its Galois closure.

At every odd prime the normalization is P¹ with u²=−d, and the only geometric nodes are at d=1 and 3±2√2. The double zeros in the discriminant stay distinct: d²−6d+1 has discriminant 32 and never vanishes at 0 or ±1 in odd characteristic. A rational node replaces two rational normalization points if split, or zero if nonsplit. The node at d=1 has preimages ±i. The other two nodes, when rational, have d=(1±√2)², so their rationality is governed by χ_p(2) and their splitting by χ_p(−1), just like the first node.

Consequently #C(F_p)=p+1−2χ_p(−1)−χ_p(−2). In classes 1,3,5,7 mod 8, respectively, the counts are p−2, p+2, p, p+4. The same argument over finite extensions raises each quadratic sign to the extension degree. Hence
`Z(C/F_p,T)=(1−χ_p(−1)T)^2(1−χ_p(−2)T)/((1−T)(1−pT))`.
The correction is exactly what gluing the nodes does to the projective-line count. The user's 1/8 wedge here reads rationality and splitting, not the original cover's monodromy or a bound on a global zeta function.

Independent direct replay: for each of the 45 odd primes ≤199 list (a,b) and (x,y) on P¹ as (j,1) for 0≤j<p plus (1,0). Count the zeros of (a+b)^4(x−y)^2+64ab(a−b)^2xy modulo p. All 45 agree with the formula.
