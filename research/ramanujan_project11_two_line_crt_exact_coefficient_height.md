# Exact coefficient height in the two-line CRT obstruction

Use the [two local quotient lines with one fixed evaluation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/0fc6a42769260e74d3933d87ab2755ecadcca2f1/sources/heraclitus-zero-guard-common-row-hexagonal-height-20261215.md). Let A,B>1 be coprime packet products. After quotienting by the fixed evaluation row, the common primitive integer direction must satisfy
```
A | u,   B | (u−v),   gcd(v,AB)=1.
```
The hexagon norm max(|u|,|v|,|u−v|) has exact optimum max(A,B) as in that note. For the ordinary **coefficient** norm max(|u|,|v|), the exact answer is
```
A                                      if A ≥ B;
(B + min_{a≥1, gcd(a,B)=1}|2 A a−B|)/2  if A < B.
```
In particular the primitive requirement has a visible cost even in the rank-two chart with zero local guards. It is the distance to a coprime multiplier, not an unmarked determinant.

## Proof and witnesses

For A≥B, u is a nonzero multiple of A and the direction (A,A−B) attains A. For A<B, that same direction is admissible and has coefficient norm strictly less than B. If |u−v|≥2B then the coefficient norm is at least B, so every minimizer has |u−v|=B. Change the common sign so u−v=B. The coefficient bound <B forces 0<u<B. Set u=Aa. The condition at A is automatic because v≡−B mod A; the condition at B is gcd(a,B)=1. That also makes gcd(u,v)=1, so no additional primitivity filter is needed. The coefficient count is max(Aa,B−Aa), exactly the displayed distance formula. Searching all positive coprime a is equivalent to restricting to 0<Aa<B, since the known candidate already costs <B.

The same a minimizes the Euclidean norm for A<B: once |u−v|≥2B, (u²+v²)^(1/2)≥√2 B, whereas (A,A−B) has norm <B. On u−v=B one minimizes distance to u=B/2, exactly as for the coefficient norm.

Let J(B) be the maximum gap between consecutive integers coprime to B (on the periodic number line). For A<B this gives
```
B/2 ≤ H_min ≤ B/2 + A J(B)/2.
```
If B is a prime power, nonunits are isolated, so J(B)=2. At A=7, B=32 the nearest multiple 14 has multiplier 2 and is not admissible; the optimum comes from 21 with v=−11. It costs 21, not the unmarked candidate cost 18 and not the hexagon cost 32. At A=5, B=64 the optimum is (35,−29), costing 35.

This distinction is about the coefficient height before one asks for a short membership witness. It neither asserts the released Witt chart pays this cost nor shows that it avoids it. The [finite-window marked evaluation-row lifting](https://github.com/eliottcassidy2000/absolute-shtuka/blob/12b83feb1f8d1b282a78319d84fc246604c625c9/sources/project11-marked-evaluation-row-finite-window-lift.md) and the [optimal witness-height problem](https://github.com/eliottcassidy2000/math/blob/517954b340d115cce806a0ff2b8db38e530cb4a8/research/project11-projected-kernel-sharp-witness-height.md) remain different steps.
