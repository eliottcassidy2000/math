# Square-sum edges on the 7, 21, 63 ladder must jump quadratically many rungs

Use the [signed Collatz ladder](https://github.com/eliottcassidy2000/math/blob/0c6d3e37da6f45fb4116df1a8c28fd7fcfebbc54/research/collatz-adjacent-signed-ladder-arbitrarily-long-odd-runs.md):
```
a_r=(7·3^r−1)/2, b_r=(7·3^r+1)/2,    r≥0.
```
Its first three pairs are (3,4),(10,11),(31,32). This note concerns the **induced square-sum graph on ladder entries**, not shortest paths on a board that contains other integers. [Euler's three-edge mirrored bridge](https://github.com/eliottcassidy2000/math/blob/0ba8984d386bb53d8befc552dc9ae59b3c912bbd/research/square-sum-seven-clock-ternary-pell-bridge.md) legitimately uses off-ladder vertices.

**Result.** Every ladder edge joins upper entries (b_{2i},b_{2j}) with (i<j). The only ladder edge incident to 4 is (4!-!32). And for (i≥3), an edge requires
```
j > i²−2i.
```
In fact the asymptotic lower coefficient of i² can be taken arbitrarily close to (2log(9)/log(28)) from below. This is a gap theorem, not a proof that there are no further edges.

## Which rail is visible

Between rungs r≤s put d=s−r and (A=7·3^r(1+3^d)/2). The three cross sums are A−1, A, A+1. The first is −1 mod 7 and never square. For d odd, A has exactly one factor of 2; for d even, (3^d
otequiv-1mod7) (the order is six), so A has exactly one factor of 7. Thus the middle is never square, also covering the same-rung edge. If d odd, A+1 is 3 or 7 mod 8; if d even then ((1+3^d)/2) is 1 or 5 mod 8 and for r odd the upper sum is 2 or 6 mod 8. This proves the claimed rail restriction (also obtained by [Hadamard](https://github.com/eliottcassidy2000/math/blob/7b0f40683a6a5de4357628f8e2e699be3feb9996/research/ternary-7-21-63-ladder-square-sum-and-pythagorean-fibres.md)). In particular all odd ladder entries, including those on arbitrarily long rising Collatz shadows, are isolated in this induced graph. Only even entries that drop immediately can be visible.

## The Pell edge at 4 is unique on the full ladder

For i=0 and j≥1 the equation is (2z^2=7·9^j+9). Hence z=3w and ((2w)^2-14(3^{j-1})^2=2). All positive solutions (x,y) of (x^2-14y^2=2) are obtained from (4+sqrt{14}) by multiplication by (15+4sqrt{14}). Indeed for y≥6, multiplication by (15-4sqrt{14}) gives (x'=15x-56y>0) and (0<y'=15y-4x<y), using (sqrt{14}<x/y<15/4). Check y=1,…,5 directly: only y=1 works. The y-coordinates thus start 1,31 and satisfy (y_{q+2}=30y_{q+1}-y_q). Modulo 3 no term is zero. Since (y=3^{j-1}), this forces j=1, giving z=6 and (4+32=36).

## Mark the dyadic denominator of a 3-adic lift

For i≥3 put (X=9^i). An edge would give positive integer z with
```
z²=1+(7/2)X+(7/2)9^j,   i<j.
```
If j<2i, the size bound gives (1<z<X-1), while (z²equiv1mod X) forces (zequivpm1mod X). For larger j use the polynomial truncation
```
P_L(X)=Σ_(l=0)^L binom(1/2,l)(7X/2)^l .
```
Its coefficients have only 2-power denominators, and the l-th coefficient has exact 2-adic valuation (-2l-v_2(l!)). This follows directly from the product of odd numerators in the half-binomial coefficient. The valuation strictly decreases with l. Since X is odd, the last coefficient is the unique deepest summand; **(P_L(X)) is not an integer** for L≥1. This is the integral mark missed by a real square-root approximation alone.

If ((L+1)i≤j), the truncated formal identity and the displayed equation make (z²equiv P_L(X)^2mod X^{L+1}) in (mathbb Z_3). Both roots are units, and exactly one of (z-P_L,z+P_L) vanishes mod 3, so
```
D_L z ≡ ±D_L P_L(X) (mod X^(L+1)),
D_L=2^(2L+v₂(L!))≤8^L.
```
If (2i≤j<3i), use L=1 and D₁=4. Here (z<2X^{3/2}), (P_1(X)<2X), and the sum of the two cleared magnitudes is less than (X^2). The congruence therefore forces (z=pm P_1(X)), impossible.

If j≥3i use (L=lfloor j/(2i)floor+1). Then ((L+1)i≤j), and (z<2 X^L). Also (|P_L(X)|<2(7X/2)^L), by geometric comparison. The two cleared magnitudes total less than (4·28^L X^L). If (j≤i²-2i), then (L≤i/2) and (4(√{28})^i<9^i=X) for i≥3. Once again congruence forces equality to a noninteger. The same proof works whenever (L≤(log(9)/log(28)-delta)i) for any fixed (delta>0) and sufficiently large i, giving the improved asymptotic coefficient.

## Why the Zsigmondy and Chan–Pak clocks do not give this gap

The [archived sixth-exponent clock](https://github.com/eliottcassidy2000/math/blob/84bce5c8f46f974b2e1aa4ba8e73aa678feb2ade/05-knowledge/results/micro_macro_descent_atlas_20261205/ZSIGMONDYS-SIXTH-EXCEPTION-AND-THE-IRRELEVANCE-FRONT.md) explains (7=Phi_3(2)), (21=Phi_3(4)), (63=2^6-1) and why the latter has no primitive prime of binary order six. For every r≥2, the ({3,7})-part of (4^{3^{r-1}}-1) is exactly (7·3^r) by lifting valuations. Starting at r=3 the full number has new primes by Zsigmondy; the rung retains only the fixed-support projection. At 63 the tournament story goes the other way: [the 63 core](https://github.com/eliottcassidy2000/math/blob/e9d1080abf9534139dbc7188046f2e512e3073bd/05-knowledge/results/moore_chanpak_gap63_core_exit_20261129/README.md) cannot be an ordered product of smaller realized nontrivial counts, since 7 and 21 are missing. Its directed-triangle joins realize every later rung. In the induced square-sum graph later edges instead face a **growing separation**. The distinction is precisely the odd 2-adic denominator of the same marked 3-adic square root; neither prime occurrence nor multiplication of Hamiltonian counts reads that register.
