# 066: Paley cyclic triple deletion gives an elliptic fourth-moment correction between cospectral tournaments

Scope: [000066-pke-from-number-partitioning](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000066-pke-from-number-partitioning) is cryptographic; manifest only inspected. Independent tournament spectral and elliptic-curve arithmetic, connecting [065](https://github.com/eliottcassidy2000/math/commit/f796f8a006e4d8f0183915d513a541c69fe42d70) with [043](https://github.com/eliottcassidy2000/math/commit/5e2d0f8662cd9a5de317cc3274e8fd8a3ce24236).

Delete any directed cyclic triangle (a,b,c) from a doubly regular tournament of order N=4t+3, leaving n=N−3=4t. Mark the three deleted orientation rows r_i,s_i,t_i on the remaining vertices. Put τ=Σ_i r_i s_i t_i. Then ALL such deletions at fixed n have exactly the same complete Gram spectrum, triangle count mean, variance and third central moment under random cut switching. But the fourth central moment is
μ4 = B_n + (3/16) τ²,
where B_n is independent of the chosen deleted triangle. On a Paley parent over F_q, τ is exactly (up to orientation sign) the negative Frobenius trace of the elliptic curve y²=(x−a)(x−b)(x−c). Thus the fourth-moment difference is exactly 3/16 times the difference of squares of elliptic Frobenius traces. This is a local Euler-factor dictionary, not BSD.

## Proof
Form U as the four rows 1,r,s,t. All individual row sums of the deleted orientations outside their triple vanish because each vertex in the triple has one outgoing and one incoming arc there and the parent is regular. Their pair dot products outside the triple are also zero: each parent pair has dot−1, and the third vertex in a cyclic triangle contributes−1. Thus UU^T=nI4. For n≥4 the remaining Gram is G=N I−U^TU with spectrum N multiplicity n−4, 3 multiplicity4. Centered Gram Q=G−(n−1)I=4I−U^TU has eigenvalues4 (n−4 times) and 4−n (4 times). The variance formula and third moment from 065 give variance n(n−4)/8 and μ3=n(n−4)(n−8)/16. The row squared energies Σ_j Q_ij² are identically 4n−16 by UU^T=nI4.

The eight named orientation pattern counts have Fourier coefficients: total n, single and pair sums0, triple sum τ. Hence n_x=(n+τ x_1x_2x_3)/8 for x∈{±1}³. For i≠j with pattern product z, Q_ij=−(1+z_1+z_2+z_3). The kernel (1+z_1+z_2+z_3)^4 has constant coefficient40 and triple coefficient24. Accordingly Σ_{i<j} Q_ij⁴=(40n²+24τ²−256n)/2. Use the exact fourth cumulant formula of 065:
μ4−3Var²=[3tr Q⁴+4Σ_{i<j}Q_ij⁴−6Σ_i(Σ_jQ_ij²)²]/256.
All terms except ΣQ_ij⁴ are independent of τ; the coefficient of τ² is 4·12/256=3/16. This proves the correction (and B_n follows by the displayed fixed expressions).

For Paley(q), the marked signs can be written r_i=χ(i−a), etc., with χ the quadratic character. Their product is χ((i−a)(i−b)(i−c)); extending the sum to all x adds zeros. The number of points on y²=(x−a)(x−b)(x−c) is q+1+τ, so τ is negative Frobenius trace. This also yields Hasse bound |τ|≤2√q for a valid split elliptic curve. No assumption of sign independence.

## Explicit cospectral witness at Paley19
Delete cyclic triple {0,1,2}: τ=0. Delete cyclic triple {0,1,8}: τ=8. Both resulting n16 tournaments have Gram spectrum 19^12,3^4, variance24, μ3=96, conference fourcount 536. Exact labeled cut enumeration (32,768 masks modulo global negation) gives fourth moments 1920 and1932 respectively, the predicted difference12. Their Γ spectra and third moments do not see the elliptic distinction, while fourth moment does.

## Dictionary
Three prior roots are the Paley quadratic character elliptic trace table, three-square deletion law 048, and the Sierpinski fourth-moment marked bank. Peers' cubic-wheel fully split discriminants and joint three-moment ranges similarly retain the actual characteristic-root structure. This construction is a direct answer to how elliptic curves can enter tournament harmonic structure, not a proof of BSD, Gilbreath or the relevant cryptographic source.
