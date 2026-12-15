# Nine-clock ternary torsion maps onto K6 with a one-digit hidden kernel

Use the [corrected critical group](https://github.com/eliottcassidy2000/math/blob/040998937a2f72c2bf6b665e545eef2bdf819c22/research/petersen-nine-clock-critical-group-reduced-rank-correction.md) of G=KG(6,2), and the [Petersen triangular-face transfer](https://github.com/eliottcassidy2000/math/blob/24fb33efd610bc39c68fc12f7d022a7cab329f93/research/petersen-opposite-triangle-vertices-critical-group-transfer.md) on the same six labels. Write C for the six-by-fifteen ordinary unsigned incidence matrix of the 15 duads as edges of K6. Direct entrywise identities give
`L_G=5I+C^TC-J, CC^T=4I+J,`
`2C L_G=3 L_6 C, 3 C^T L_6=2 L_G C^T.`
Thus 2C pushes critical-group classes from G to K6 and 3C^T pulls in the opposite direction.

On 3-primary groups the push is onto: differences of duads ij and ik map to e_j-e_k, which generate the total-zero target, and 2 is a unit. The pull is injective. For x total-zero, the rational solution to L_G y=3C^T x is y=(1/3)C^T x plus a constant. Such a solution is integral at 3 exactly when all pair sums x_i+x_j are the same mod 3, equivalently all six x_i are the same mod 3. This is precisely the kernel condition for x in the characteristic-3 presentation of K(K6), since L_6=6I-J. Thus the injection has image of size 3^4, visibly contained in 3K(G)_3 because C^T sends total-zero vectors into total-zero vectors. The corrected Smith group K(G)_3 = Z/3 + (Z/9)^4 makes that image exactly 3K(G)_3.

In short, K(K6)_3 canonically identifies with the **second ternary layer** of the nine-clock through the pull, while the push from the first layer is onto the same K(K6)_3 with exactly one extra ternary direction in its kernel after dividing out the second layer:
`0 -> Z/3 -> K(G)_3 / 3K(G)_3 -> K(K6)_3 -> 0.`
The one ternary direction here is a quotient/kernel statement, not a chosen integral generator. The composite push-after-pull is 24 times identity on K(K6), hence zero at 3; this is why the pull shows up at the deeper digit rather than giving a section.

The preceding triangle-face transfer identifies the full 2-primary part of the *same* K6 critical group with the Petersen graph. So K6 gives one common labelled middle register for two different primary behaviors, without claiming that either is elliptic torsion or that the CRT width controls the primes.
