# A sparse constructive inverse for shifted-power Haar covers

December 10, 2026. [Euler's exact Haar covers](https://github.com/eliottcassidy2000/math/commit/3bb5f68d97aca3a9877775e530abed58fc62378f) show why every target occurs. There is also a direct digit constructor, using only a few of the available shifted powers, that finds the **minimum** number of nonzero variables for each individual target.

Let \(p\) be odd and consider
\[
\Phi(x)=\sum_i p^{d_i}\lambda_i x_i^{e_i}
\]
with \(\lambda_i\in\mathbb Z_p^\times\), \(\gcd(e_i,p-1)=1\), \(0\le d_i<e_i\), and the progressions \(d_i+e_i\mathbb Z_{\ge0}\) a disjoint cover of the nonnegative valuations. Put \(b_i=v_p(e_i)\). A term starting at valuation \(k=d_i+e_i v_p(x_i)\), once its leading unit digit is chosen, has a **fixed** residue mod \(p^{k+b_i+1}\); at and above that precision it is adjustable without restriction. This is the [unit power window](mixed_wild_critical_orders_finite_padic_image_20261210.md), specialized to the case when every first digit is allowed.

## The exact greedy rule

For a nonzero target \(z\) let \(t=v_p(z)\). Start by using the unique slot whose progression contains \(t\): choose its Teichmüller unit so it matches the target's first nonzero digit. Record the earliest adjustable depth, initially \(t+b_i+1\). Scan the digits between \(t\) and that depth:
- If the current partial sum already matches the next digit, leave its slot unused.
- Otherwise use the unique slot assigned to that valuation and choose its nonzero Teichmüller unit to supply the discrepancy. The new term may reduce the earliest adjustable depth to its own starting valuation plus \(b_j+1\).
- As soon as the earliest adjustable depth is reached, modify one slot with that deadline to absorb the entire remaining tail. Concretely divide the required new unit by its current unit value and take the \(e_j\)-th root of the resulting \(1+p^{b_j+1}\mathbb Z_p\) principal unit by logarithm and exponential. All earlier digits remain unchanged.

No scanned slot can have already been used: its next possible starting valuation is at least \(e_i\ge b_i+1\) above its earlier start, so its tail would already be adjustable by then. The rule finishes after at most \(b_i+1\) active slots, using the order of the first slot to set the bound. The zero target uses none.

For optimality, distinct nonzero slots have distinct starting valuations. The smallest therefore cannot cancel, and the first slot and its digit are forced. At any digit before the first adjustable tail, earlier slots are fixed there by their leading unit marks, future slots make no contribution, and there is exactly one slot that could start at this digit. A nonzero mismatch forces that slot and its leading digit; a zero mismatch forbids it. Induction proves that the constructor's active slots are unavoidable up to the moment it can finish, so no representation uses fewer.

## Uniform exponents and the ternary cube

For the equal-exponent cover \(d=0,1,\ldots,e-1\), all \(b_i=b\), so no later activation moves the first deadline \(t+b+1\). Exactly the next \(b\) digits are tested. The worst-case minimum is \(b+1\), and, for a Haar target conditioned on any valuation \(t\), the minimum number of nonzero variables has law
\[
1+\operatorname{Binomial}(b,1-1/p).
\]
Indeed successive discrepancy digits are independent and uniform by triangular subtraction of the previously determined contributions. The same argument gives a finite stopping recursion for a mixed cover: a nonzero discrepancy adds one slot and shortens the deadline if its unit window ends sooner.

In particular, every element of \(\mathbb Z_3\) is a value of \(x^3+3y^3+9z^3\) with at most **two** nonzero variables; exactly two are required for two-thirds of targets at each fixed valuation. This is an explicit inverse rule for the Haar construction, not just an existence proof from its Fourier transform.
