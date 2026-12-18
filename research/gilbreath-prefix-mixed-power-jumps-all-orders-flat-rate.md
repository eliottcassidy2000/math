# All-orders flatness survives mixing several power jumps

The [rare-doubling cancellation](https://github.com/eliottcassidy2000/math/blob/72cae9b13625d595db7589d7f10ce2ba9e4d73e8/research/gilbreath-biased-prefix-flat-rare-doubling-rate.md) is not restricted to a single jump. Fix any integer b≥2. At each step, subtract one with probability u=1−p, and multiply the positive state by b^d with probability p η_d, where d runs over a fixed finite set of positive integers, η_d≥0 and Ση_d=1. Kill state zero. The late finite-first-hit tail has a single dominant rate λ(p), and
```
λ(p) = u + p Σ_d η_d b^(−d) + O_N(p^N)    for every fixed N.
```
For example, equal chances of doubling and quadrupling among the rare jumps give rate 1−5p/8 to every algebraic order. The mechanism is a common power lattice, not a requirement that all jumps have one size. This is the synthetic prefix automaton.

## The denominator on the power lattice

Put y=uz, β_d=pη_d/u and Z(t)=Σ_d w_d t^d with w_d=β_d y/(1−y). Write the first-hit generating family in the form
```
H_n(z)= y^n A(y^n)/A(1),   A(t)=Σ_(k≥0) a_k t^(b^k−1), a_0=1.
```
The displayed argument is equivalently handled by the index series U(t)=Σ_k a_k t^k: substituting into H_n=yH_(n−1)+yΣβ_d H_(b^d n) yields, with j_k=b^k−1,
```
j_k a_k = −r_(j_k)(s) Σ_d w_d a_(k−d),
s=−log y,
r_j(s)=j(1−e^(−s))/(e^(js)−1),
```
where absent indices have zero coefficient. The recurrence follows from j_k=b^d j_(k−d)+(b^d−1), and the formal first-hit solution is unique coefficient by coefficient. Both A(1) and U(1) are the common denominator.

At the nominal rate λ₀=u+pΣη_d b^(−d), the w_d equal η_d/(Ση_j b^(−j)), independent of p, and Z(1/b)=1. Setting s=0 gives U_0(bt)=(1−Z(t))U_0(t), hence
```
U_0(t)=∏_(j≥1)(1−Z(t/b^j)).
```
In particular U_0(b^h)=0 for every integer h≥0.

## Why every derivative vanishes

For each positive derivative order m, the coefficient of s^m in r_j(s) is a polynomial in j, by the local exponential series. As r_(−1)(s)=1 identically, this polynomial vanishes at j=−1. Expressed in B=j+1, it is therefore a combination of strictly positive powers B^r, r≥1. On the power lattice, multiplying a k-th coefficient by B^r=b^(kr) amounts to replacing t by b^r t.

Expand U(t;s)=Σ_m U_m(t)s^m formally at the nominal weights. At each order m>0 the recurrence has the form
```
U_m(bt)=(1−Z(t))U_m(t)
          + linear combination of Z(b^r t)U_i(b^r t), i<m, r≥1.
```
First evaluate at t=1/b. The first term vanishes by Z(1/b)=1, and all other terms vanish by the lower-order claim at powers b^(r−1). This gives U_m(1)=0. Then evaluate at t=1,b,b²,… to propagate U_m(b^h)=0. This proves cancellation to all orders. Termwise derivatives are justified uniformly for s near zero on the right: the recurrence expands into paths with index increments in a fixed finite set, each contributing a denominator product growing like b^(k²/(2D)+O(k)) for largest jump index D, while at each fixed derivative order the extra factors grow at most exponentially in k. The integral ratio estimate for r_j in the [single-jump remainder](https://github.com/eliottcassidy2000/math/blob/1efa124036afdc2e9999284607e8efdb537dabea/research/gilbreath-rare-doubling-flat-error-log-square-and-bulk-tilt.md) supplies the derivative bound.

When varying y at fixed p, all w_d vary by one scalar. In the s→0 product, the first positive zero in that scalar is simple and is at Z(1/b)=1, since every coefficient of Z is nonnegative and Z(1/b^j)<1 for j>1 at that normalization. Uniform convergence gives a nearby simple root, with derivative bounded away from zero, and no earlier root (for a sufficiently small scalar the absolute nonconstant sum is uniformly <1). The all-orders cancellation moves this root by O_N(p^N) from the nominal value in the scaled coordinate, hence also in λ.

For completeness, the same finite-core isolation as for one jump proves that the first pole gives the positive unique exponential tail at each 0<p<1. Use any allowed multiplier B=b^d: two jumps with intermediate state anywhere from a+1 to Ba give a total first-return weight increasing linearly in a at z=1/u, so a finite core crosses before 1/u. Tail elimination then applies. The loops from 1 of lengths B and 3B−1 have gcd 1, excluding other poles of the same modulus. No earlier denominator zero can cancel for all starting states, since A(y^n) tends to 1 for a fixed y<1.
