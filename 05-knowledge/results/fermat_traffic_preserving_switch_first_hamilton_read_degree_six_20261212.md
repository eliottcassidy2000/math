# Triangle-traffic-preserving cut switches first separate Hamilton bias in degree six

2026-12-12. Strengthens the [minimal twelve-vertex witness](fermat_lambda_preserving_cut_switch_first_hamilton_separator_order_twelve_20261212.md) from a comparison at one bias to a sharp all-orders low-degree obstruction. The object is the unnormalized polynomial H_A(t)=Σ_(vertex orders) ∏_(consecutive i,j)(1+t A_ij) of a genuine signed tournament. Thus H_A(1)/2^(n−1) counts Hamilton paths. The term λ denotes the labeled number of directed triangles through each unordered edge.

**Theorem.** Every single cut switch preserving λ preserves H_A through degree four, even without assuming it preserves the labeled score vector. (Odd coefficients vanish identically by reversing the order.) Degree six is sharp. On the earlier twelve-vertex witness, taking switched minus original gives the exact polynomial
```
368640 t^6 + 98304 t^8.
```
In particular that switch strictly increases the weighted Hamilton response at every nonzero real bias, not merely at bias one.

## A quartic identity for signed tournaments

Use s=A1, S₂=Σs_i², S₄=Σs_i⁴, W=||As||², and M=Σs_i²(As)_i. The quadratic coefficient is (n−2)![n(n−1)−S₂]. The quartic identity is
```
2[t^4]H_A/(n−4)! = n(n−1)(n−3)(n−5)
 + (−2n²+18n−26)S₂ + S₂² − S₄ − 2W + 4M.
```
Here is a reproducible contraction proof. Runs of marked edges must have even length: reversing one odd run changes its sign and leaves unrestricted vertex-order counts unchanged. The surviving forests in degree four are a path with four edges and two disjoint paths with two edges. After contraction there are (n−4)! orders, and exchanging the latter two components divides their ordered count by two. Double the sum as on the left. To impose injectivity of each forest, sum over partitions of its vertices with weights ∏_blocks (−1)^(size−1)(size−1)!. Discard a loop and orient every remaining factor from smaller to larger, multiplying by its reversal sign. Relabel each multigraph to its lexicographically least sorted edge list; if an automorphism reverses the product sign, drop it. The following table gives all surviving coefficients (an edge listed twice means a squared factor). The right column evaluates the corresponding unrestricted vertex sum using A_ij²=1−[i=j].
```
edge list          coeff  unrestricted sum
01 01 01 01           6   n(n−1)
01 01 01 02         −12   S₂
01 01 02 02          −7   n(n−1)^2
01 01 02 12          −2   S₂−n(n−1)
01 01 02 23          −8   −(n−1)S₂
01 01 02 03           8   (n−1)S₂
01 02 13 24          −2   W
01 01 23 23           1   n²(n−1)²
01 01 23 24          −2   n(n−1)S₂
01 01 02 13          −4   −S₂
01 02 03 14           4   M
01 02 03 04          −1   S₄
01 02 34 35           1   S₂²
```
For the quadratic identity the same cancellation leaves just one two-edge injective path. The quartic table was independently checked against endpoint-subset coefficient DP on 240 signed boards of orders 4–9.

## Why traffic freezes the quartic

Write the internal blocks as U,V, their internal scores as u,v, and the cross block as C. Let the constant row and column sums of C be α and β respectively. The traffic condition is L_U C=C L_Vᵀ, with L_U=U−diag(u), L_V=V−diag(v). Apply this identity and its transpose to the all-ones vectors: Cv=0 and Cᵀu=0. Before switching, scores are (u+α1,v−β1); after switching, use (u−α1,v+β1). In particular S₂ is unchanged because each internal score vector sums to zero.

The two corresponding As vectors are (Uu−αβ1±αu, Vv−αβ1∓βv). Their squared norms coincide, since uᵀUu=vᵀVv=0, and the internal score vectors have zero sum. Finally, taking before minus after,
```
ΔS₄ = 8αΣ u_i³ − 8βΣ v_i³,
ΔM  = 2αΣ u_i³ − 2βΣ v_i³.
```
For ΔM the additional mixed terms are multiples of uᵀUu, vᵀVv and the score sums, all zero. Hence 4ΔM−ΔS₄=0, proving invariance through quartic order, not just for balanced boards but for every traffic-preserving cut switch.

To replay degree six and the full example use the literal U,V,C boards from the previous note. Keep a polynomial D(S,v) per current visited set and endpoint. Seed each singleton with 1, and add (1+tA_vw)D(S,v) to D(S∪{w},w) for each unused w. Both polynomials have c₀=479001600, c₂=406425600, c₄=125153280 and c₁₀=112640. The original and switched pairs (c₆,c₈) are (15943680,1354752) and (16312320,1453056). This is an exact detector distinction for the marked tournament dictionary, not a result about the analytic absolute-shtuka chart.
