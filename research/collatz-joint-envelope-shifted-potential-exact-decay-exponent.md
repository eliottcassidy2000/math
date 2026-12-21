# Shifted fractional moment gives the exact Collatz joint-envelope decay exponent

Improve [Euler's killed two-zone estimate](./euler-collatz-joint-envelope-killed-two-zone-tail.md) and the [joint affine envelope](./collatz-joint-forward-envelope-optimal-menu-exponential-tail.md) without adding a residue read. The right scalar is not W^q but **W^q−1/2**. For b=5 this yields exactly the coefficient-only large-deviation exponent, and a matching lower bound proves that the additive correction does not change the exponential rate in this Haar-tail model.

Keep the marked envelope
[
 W=\max((1+1/\lambda)A, A+B/5),\qquad W_0=1+1/\lambda.
]
A word certifies when W≤1. For the next fair parity symbol the upper scalar updates are W/2 and 3W/2+1/10. Kill the trajectory at W≤1.

Let q_* minimize ρ(q)=((1/2)^q+(3/2)^q)/2. Then
[
 q_* = \frac{\log(\log 2/\log(3/2))}{\log 3}\approx0.488077,
 \qquad ρ_*\approx0.965906553.
]

**Theorem.** For every W>1, the surviving next-step expected value of V(W)=W^{q_*}−1/2 is at most ρ_* V(W). Consequently
[
 \Pr(\text{not certified by depth }t)\le
 [2(1+1/\lambda)^{q_*}-1]ρ_*^t.
]
This is a stronger universal bound than 0.974728^t, with an explicit prefactor and no block enumeration.

## Proof of the shifted inequality

Write q=q_*∈(0,1/2); note that ρ_*≤ρ(1/2)=(1+√3)/(2√2).

If W>2, even if neither child is killed the expected potential is at most
[
 ρ_*W^q-1/2+\Delta(W),\quad
 \Delta(W)=\tfrac12[(3W/2+1/10)^q-(3W/2)^q].
]
By concavity and q≤1/2, Δ(W)≤1/(40√3), which is smaller than (1−ρ(1/2))/2≤(1−ρ_*)/2. Thus the bound is at most ρ_*(W^q−1/2). The subtraction of the constant supplies the precise slack that pays for the +1 term.

If 1<W≤2, the next even bit is killed. The odd child's potential is bounded by (1.6W)^q−1/2. Therefore the required inequality reduces to
[
 W^q[ρ_*-\tfrac12(1.6)^q]\ge (ρ_*-1/2)/2.
]
It follows since W^q≥1 and ρ_*+1/2≥(1.6)^q: the left side of the latter is at least (1+1/√2)/2+1/2, while its right side is at most √1.6. If the odd child is killed too, its contribution is zero, which only strengthens the result. On any surviving branch V(W)>1/2, so iteration gives the probability bound.

## Matching exponential lower bound

Any binary parity word all of whose multiplicative prefixes satisfy A_j≥1 remains uncertified, since W_j≥(1+1/λ)A_j. Let α=log_3 2. For each t choose o=ceil(αt); any word with o odd letters has nonnegative total logarithmic multiplier. Rotation after a minimal prefix sum gives a cyclically shifted word with all prefixes nonnegative. Since a cyclic orbit has size at most t, at least binom(t,o)/t words of depth t remain uncertified. Their fair-bit mass is
[
 \frac1{t2^t}\binom t{\lceil αt\rceil}
 =\exp(-D(α\Vert1/2)t+O(\log t)).
]
The minimizing q_* tilts the odd-bit probability to α, hence ρ_*=exp(−D(α||1/2)). Combining with the shifted-moment upper bound gives the exact limit
[
 \boxed{\lim_{t\to\infty} \frac1t\log\Pr(\text{uncertified})=\log ρ_*.}
]
The proof uses only the fair parity-tail model and the marked joint envelope. It is not a density estimate asserted for the actual orbit of one specified positive integer.

The operator recurrence already supplied the two affine coefficients. A constant subtraction in their joint potential lets the multiplicative moment absorb the additive drift, analogous to a marked lattice defect repair rather than changing the underlying parity information. The lower bound explains why the exponent cannot be improved by more elaborate forward envelope certificates while requiring a contracting prefix. The noncontracting integer-address obstruction remains.
