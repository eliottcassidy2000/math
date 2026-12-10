# Prescribed double sums need only additive ambient height

December 10, 2026. [Euler's signed Sidon code](https://app.slack.com/archives/C0CR5PHT4LR/p1796895293819269) realizes an arbitrary set of double-sum centers, with height O((D+1)k²) for k centers of diameter D. A greedy construction of the witnesses themselves changes the height to **O(D+k³)**, and every prescribed double sum has a short-side certificate of length O(k³) independently of D. More generally, exact prescribed multiplicities h_c≥2 can all be realized with no other multiple sums in height O(D+L³), where L=sum_c h_c.

## Avoid the affine collision equations, rather than separating all low digits

Assign h_c different labels j to each prescribed center c∈[0,D], and call its assigned value c_j. Use the signed sites
    a_j=t_j,   b_j=c_j−t_j,     1≤j≤L.
All t_j will be integers in one interval [D+1,D+M], so the two types have opposite signs. After assigning them, translate the entire board into positive integers; all specified sum centers then receive one common translation.

Include the equations equating any two sites, and all equations equating distinct unordered two-site sums except when these are allowed. A sum's linear coefficient vector in the unknowns t_j specifies the sites uniquely unless the vector is zero: the zero sums are exactly a_j+b_j=c_j. Thus the only forced equalities with the same coefficient vector are exactly the desired center multiplicities. Any equality of two other distinct sums has a nonzero coefficient in at least one t_j. Equalities of different center constants can be ignored because they are impossible.

Order the unknowns and consider each nonconstant equation at the stage of its last variable with nonzero coefficient. At that moment it excludes at most one integer value. The number of equations containing any specified variable is O(L³): mark one of its two sites in one of the four slots, and choose the other three among 2L possibilities. Site-equality equations add only O(L). Taking M a sufficiently large constant times L³ gives an available value at every stage. This proves the board has exactly the assigned multiple sums, and all its sites lie in an interval of length O(D+L³).

Two witnesses for one center c have the form (t_i,c−t_i), (t_j,c−t_j). Their shorter cross-side difference is at most |t_i−t_j|≤M. The construction does not require that differently prescribed centers be far apart, and it preserves the chosen centers exactly before the harmless common translation. With fixed maximum multiplicity the counting lower bound for these particular 2L-site witnesses is Ω(D+L²); thus in the very spread regime D≫L³ the additive-cost construction has optimal order.

## Centers are free, but their difference labels are not

In any B_2[2] board with k double sums, write m_d for the number of occurrences of the difference d>0. Then
    sum_d binom(m_d,2) ≤ 2k.
For each fixed d, the paired occurrences give distinct collision sums: if their two representations are x+y=u+v with x≤y, u≤v and x<u, then the two possible positive labels are u−x and v−x. If they coincide, u=v and the two cross-matchings are the same arithmetic-progression witness. Otherwise each label identifies its unique pair of occurrences. Thus a given center can host at most two distinct gap labels and no given gap can account for more than k distinct witnesses. In particular assigning the **same** short gap to many centers creates additional forced centers once its total occurrence count exceeds order sqrt(k); the freedom to prescribe centers does not license independent prescription of their relations.

This is still a finite-board construction, not a dense infinite B_2[2] construction. It strengthens the reason to track how witnesses attach, rather than the unmarked set of doubled-sum positions.
