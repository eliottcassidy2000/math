# Repeated cyclotomic depth forces a hierarchy of raw drift

The [two-seam example](https://github.com/eliottcassidy2000/math/commit/7cd2242d56c3555f1823c444b0b7c8b1a7c56ce2) used a repeated root to make forbidden odd-level excess vanish at rate 1/m. For a wholly cyclotomic binary motif, one can read the unavoidable polynomial drift degree of every exact integer window directly from the multiplicities of its factors. This gives a hierarchy of stronger lower bounds on the excess.

Take a binary motif polynomial B with constant coefficient one and only roots of unity. Write h=B(1) and let L be a common period of its roots. The root 1 does not occur, and let J be the largest root multiplicity. For k≥1 put
```
D_k=gcd(B,(z^L−1)^k),
j(m)=min{k≥1 : h divides m·D_k(1)}−1 .
```
The minimum exists because D_J=B. Then j(m) is exactly the **least polynomial degree** of an integer bi-infinite solution of B(E)x=m, read on each progression modulo L. Here E is the forward shift. In particular j=0 recovers the [distinct-factor exact modulus](https://github.com/eliottcassidy2000/math/commit/d617b48baa993f8b45193dbe522bb772754d4013). For j(m)≥1 the optimal periodic cover has
```
density − m/h  ≥  c_B (m+1)^(-1/j(m)).
```
No matching upper bound for higher drift is asserted here.

**Divisibility is exactly the degree test.** Having all progression degrees <k is equivalent to (E^L−1)^k x=0. Also (E−1)B(E)x=0. The monic gcd of (z−1)B and (z^L−1)^k is (z−1)D_k; by Bézout this makes D_k(E)x a constant. Applying B/D_k reads its value as mD_k(1)/h. It must be integral. Conversely, solve D_k(E)x=mD_k(1)/h from any integral initial window. Both end coefficients of D_k are units (monic with constant ±1), so this generates an integral bi-infinite solution. Since (z−1)D_k divides (z^L−1)^k, it has progression degrees <k, and multiplying by B/D_k gives the required original exact recurrence.

**A bounded exact window cannot hide its degree.** A run of N zero-slack *starts* obeys the exact B recurrence, and at its starts the actual nonnegative raw marks satisfy x_i≤m. Extend the run's first recurrence window to a bi-infinite exact sequence using the unit end coefficients. Its marks agree at all these starts. Every residue-lane sequence is a polynomial of degree ≤J−1; at least one lane has degree d≥j(m). Its unit-step d-th difference is a nonzero integer. Evaluating it instead on d+1 points at spacing t inside the run multiplies that difference by t^d. Since all chosen marks are in [0,m], its absolute value is at most 2^d m. Taking t proportional to N/(Ld) yields N=O_B((m+1)^(1/j(m))). The nonnegative integer slack therefore pays at least one unit per that many sites on a periodic cover. Dividing its average by h proves the formula.

**A binary second-drift example.** Take B=(1+z)(1+z³)(1+z⁹), a binary eight-point motif since all subset sums of 1,3,9 are distinct. The repeated Φ₂ is the only prime-power-order factor with value above one at 1. Thus h=8, D_1(1)=2, D_2(1)=4 and D_3(1)=8. For odd m the raw exact lane is necessarily quadratic somewhere, and the forbidden excess is at least order m^(-1/2). For m≡2 mod 4 the drift is linear somewhere and gives the weaker inverse-m obstruction. This is a clock-multiplicity effect, not a prime-contact assertion.
