# The two endpoint counting laws for the Artin wall Fourier decoder

The [interior power-law result](https://github.com/eliottcassidy2000/math/blob/5366f463ff8799e5304b8370fc01fc82a4423b17/research/artin-wall-profile-fourier-spectral-and-regular-variation-decoder.md) assumes a counting exponent strictly between zero and two. At those two endpoints the dominant range changes: large arguments supply a logarithmic primitive at zero, while small arguments supply a truncated second moment at two.

Use that note's notation F(x)=integral_0^1 exp(ixu²)du, K(x)=−log |F(x)|², N(u)=#{i:b_i≥u}, and D(t)=sum K(tb_i), for t→+∞. Near zero K(x)=v x²+O(x⁴), where v=Var(U²)=4/45. At infinity K(x)=log x+O(1).

**Logarithmic accumulation.** If N(u)~C(log(1/u))^β with β≥0, then
```
D(t) ~ C/(β+1) · (log t)^(β+1).
```
The formula also includes a finite profile, β=0 with C its size. In particular infinitely many exponentially decaying weights (β=1) leave a squared-log Fourier envelope.

**Critical square-summable accumulation.** If N(u)~C u^−2 (log(1/u))^−β with β>1, then
```
D(t) ~ (8C)/(45(β−1)) · t²/(log t)^(β−1).
```
The residual is still o(t²), so it cannot mask the Gaussian term in the exact quadratic limit, but the separation can be only logarithmic.

## Proof

Write T=log t. In the first case the terms with tb_i≥1 equal sum log(tb_i)+O(N(1/t)). By layer integration the main sum equals integral_(1/t)^∞ N(u)du/u; integrating the counting asymptotic gives C T^(β+1)/(β+1). The small-argument part is bounded by O(t² sum_(b_i<1/t) b_i²), which is O(T^β) from sum_(b_i≤x) b_i² ≤ 2 integral_0^x u N(u)du and the exponential decay after the change to log coordinates. This also covers bounded N.

In the critical case the exact truncated identity (with a harmless endpoint convention) is
```
sum_(b_i<x) b_i² = 2 integral_0^x u N(u)du - x² N(x)
 ~ (2C/(β−1)) (log(1/x))^(1−β).
```
Fix 0<ε<1. For b_i<ε/t, substitute the near-zero expansion, incurring a relative O(ε²) error, and use the truncated identity. For b_i≥ε/t, continuity and the Fresnel tail imply K(tb_i)≤C_ε(1+log(tb_i/ε)). Layer integration thus bounds these terms by O_ε(t² T^−β): below u=t^−1/2 use the uniform bound N(u)=O(u^−2 T^−β), and above it use N(u)=O(u^−2) on its bounded support. Let ε→0 after t→∞.

These are forward laws for exact limiting distributions, not Tauberian converses, finite-sample guarantees, or statements about the arithmetic Artin grid.
