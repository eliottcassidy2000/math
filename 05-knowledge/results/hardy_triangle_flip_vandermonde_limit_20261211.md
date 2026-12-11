# A Vandermonde law for a cyclic triangle flip in a random tournament

This strengthens the [triangle-flip RMS bound](hardy_quadratic_hamilton_fluctuation_and_triangle_flip_20261211.md). Fix three marked vertices with cyclic orientation τ (the 3×3 skew matrix with entry +1 for a directed arc), and reverse that triangle. All exterior arcs are independent fair signs. For H′ minus H, and μ=N!/2^(N−1),
```
N^(5/2) (H′−H)/μ  ⇒  −4(Uᵀ τ V − det Vandermonde(U))
```
where U,V are independent standard Gaussian triples and the convention for the last term is τ_01=τ_12=τ_20=1 and det Vandermonde(U)=(U₀−U₁)(U₁−U₂)(U₂−U₀). For the other orientation negate the displayed variable, which has the same law. Under these conventions the limiting second moment is 288, and convergence holds in second moment. The cubic term is an actual local move effect; it is not the global score fluctuation, which is identically unchanged by the flip.

## Which Fourier terms survive?

As in the previous note, the H/μ expansion is supported on disjoint even path runs, with coefficient 2^c/(N)_d times their orientation signs. Conditional on the oriented triangle, flipping an odd number of its edges doubles the sign change; a support using all three triangle edges is impossible. Thus each surviving exterior monomial uses exactly one marked edge. The degree-two contribution vanishes because the scores are preserved.

The degree≥8 contribution has squared norm O(N^−6) after the flip, by the degree-weighted mass bound and equal edge influences, followed by conditioning on the cyclic orientation. At degree six, a four-run plus a wedge, or a single six-run, costs O(N^−6) or less after the flip: there are at most six outside vertices once an internal edge is fixed, and coefficients are O(N^−6). The largest family, three disjoint wedges, has seven outside vertices only when the two other wedges lie entirely outside the triangle. In this case the one external arc of the first wedge attaches to a single triangle vertex; either of its two internal neighbors can finish the wedge, with opposite coherent signs on the cyclic orientation. They cancel exactly. The remaining six-degree terms use at most six outside vertices and have squared mass O(N^−6). In these counts a given exterior support can have at most three internal-edge completions.

At degree four the same cancellation removes every four-outside-vertex support. At most two outside vertices contributes O(N^−6) in squared norm. With exactly three, the surviving exterior supports are the following, with all x,y,z outside and distinct. Use A_ax=+1 when marked a beats x, and Z_yz=+1 when y beats z.

* **A chain and a separate attachment:** edges a–x, b–y, y–z for a≠b. The internal edge ab makes the four-run x→a→b→y→z, with orientation product −τ_ab A_ax A_by Z_yz. The internal edge ac with c the third marked vertex makes two wedges, with the opposite sign; bc gives odd runs. After reversal the combined coefficient, expressed in A_ax A_by Z_yz, is −4τ_ab/(N)_4.
* **A two-leaf star and a separate attachment:** edges a–x, c–y, c–z, with a≠c and with {y,z} unordered. The remaining marked vertex b completes the wedge through a; the second wedge is centered at c. No other internal edge is allowed, as it would give degree three at c. The coefficient in A_ax A_cy A_cz is −8τ_ab/(N)_4.
* In the remaining patterns either all three external edges form an exterior path attached to one marked vertex (the two possible internal neighbors cancel), or the three attach separately to the three vertices (every internal completion gives odd runs), or no completion to even runs is possible. Equivalently a completed four-run has the internal edge at the end (cancels) or at an inner position (first family), and two completed wedges have the other wedge entirely outside (cancels) or touching the third marked vertex at an endpoint or center (the first or second family).

## From the two families to the distribution

Let n=N−3, U_a^(n)=n^(-1/2)Σ_x A_ax, V_b^(n)=n^(-1)Σ_(y≠z) A_by Z_yz. Removing the distinctness restriction between x and the other two indices changes the normalized family sums by O(n^−1/2) in L²: there are O(n²) coincident terms with bounded support multiplicity (in each product a≠b or a≠c). The two sums, divided by n^(3/2), thus converge like U_a^(n)V_b^(n) and U_a^(n)((U_c^(n))²−1)/2, respectively.

The U's converge to independent normals. Given all incident arc signs, the V's are linear combinations of the independent outside edge signs with coefficients (A_by−A_bz)/n. Their conditional covariance tends in probability to I₃, using the exact identity Σ_(y<z)(u_y−u_z)(v_y−v_z)=nΣ_y u_yv_y−(Σ_yu_y)(Σ_yv_y). Their largest coefficient is O(1/n), giving a conditional Gaussian CLT and asymptotic independence from U. Uniform moment bounds of every fixed order follow from the linear-form moment bound (first for V conditionally, and then for U), so the limiting polynomial moments up to degree two transfer, together with the L²-negligible Fourier terms.

The resulting expression is −4[UᵀτV+Σ_(a≠b)τ_ab U_a(U_c²−1)]. The latter sum is minus the displayed Vandermonde. The two parts are uncorrelated because V is independent and centered. Their variances are 6 and 12 respectively (the last follows by expanding the cubic and using independent standard Gaussian moments). Multiplication by 16 gives 288.
