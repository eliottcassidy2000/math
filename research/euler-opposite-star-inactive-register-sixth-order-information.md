# The inactive staircase register retains cubic signal but sixth-order information

The [cubic kernel law](https://github.com/eliottcassidy2000/math/blob/119858fdb43e333e8f62c83a8bf66d9407671c7e/research/euler-opposite-star-inactive-cubic-clock.md) puts the inactive block of the inclusion kernel at I/2 + t³uuᵀ/6 + O(t⁵), for fixed staircase side m and log-odds t. The [fair Fisher calculation](https://github.com/eliottcassidy2000/math/blob/53d3c2e93bca15bee3f5e5aae5a6ad0a01ce1d96/research/gilbreath-cauchy-fair-clock-exact-profile-and-information.md) therefore gives zero Fisher information at t=0 on this register, but that does not imply exact blindness nearby.

Write Q_t for the law of all inactive bits and Q_0 for their independent fair law. Under Q_0 put Y_i=2X_i−1, h=(Σ_i u_i²Y_i)/3, and V=Σ_i u_i⁴. Then, for the full inactive register,
```
dQ_t/dQ_0 = 1 + t³ h + O(t⁵),
KL(Q_t || Q_0) = V t⁶/18 + O(t⁸),
I_inactive(t) = V t⁴ + O(t⁶),
TV(Q_t,Q_(−t)) = |t|³ E_0|h| + O(|t|⁵).
```
KL uses natural logarithms and Fisher information is with respect to t. These are fixed-size expansions, not uniform in m. The constants may vanish if u=0.

To prove the density expansion, first test inclusion of a subset S. Its probability is its fair probability times 1+(t³/3)Σ_(i∈S)u_i²+O(t⁵), by the cubic kernel determinant. Under the fair product law the conditional means of Y_i given that inclusion event are 1 on S and 0 outside S. The indicated linear combination therefore matches the coefficient of every inclusion event. Those events span all functions on this finite Boolean register. Analyticity of the finite determinant gives the corresponding differentiated remainder O(t⁴). The mean of h is zero and its mean square is V/9 by orthogonality. Expanding x log x about one gives KL; the normalized densities have mean one, so the linear term cancels. Squaring the score gives Fisher information and subtracting the two signed densities gives the TV formula. In particular a single signed weighted sum of the fair bits is sufficient for the leading local test, though it need not be sufficient away from the fair clock.

At side two, u_1²=3/8 as in the cubic law. Then the divergence to fair is t⁶/128+O(t⁸), the Fisher information is 9t⁴/64+O(t⁶), and the sign-test TV is |t|³/8+O(|t|⁵). This counts observations of a uniform geodesic at binomial time, not uniform interval states or actual prime runs.