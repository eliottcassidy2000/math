# Exact image of every marked 3-adic comparison box, including the balanced box

Extend the [per-residue gluing test](https://app.slack.com/archives/C0CR5PHT4LR/p1797049295095859) to the cases where the centered height already vanishes modulo the observed depth. Work in the [exact ramified coordinates](hadamard_sunrise_ramified_3adic_exact_norm_and_mark_20261212.md), so a unit triple r_1(1,b,c) with b,c∈1+3Z_3 reads
```
 d=(1+b+c)/(r_1² b c),       T−9=2(U²+3V²).
```
Fix a full marked input residue mod 3^k, k≥1, using a representative (r_0,U_0,V_0) with outputs (d_0,T_0). Free both outputs d and T. The divisor is necessarily d≡d_0 mod 3^k. Given such a d, pick U_* satisfying
```
 U_* ≡ U_0 − (r_0²/2)(d−d_0)       (mod 3^(k+1)).
```
All exact heights from the residue and that d are **precisely** the values of 9+2(U²+3V²) on the unequal-precision box
```
 U∈U_*+3^(k+1)Z_3,       V∈V_0+3^k Z_3.
```

## Derivation of the unequal precisions

The analytic norm coordinates are identity modulo 3 in the scaled variables (b−√c)/3 and (√c−1)/3. Thus a change by 3^k satisfies Δb≡ΔU+ΔV and Δc≡2ΔV modulo 3^(k+1). In the original formula for d, the partial derivatives at b,c≡1 are d_b≡d_c≡−2/r_0² mod 3, and d_r is divisible by 3. All quadratic remainders in (r_1,b,c) are divisible by 3^(2k). Consequently d−d_0≡−2 ΔU/r_0² mod 3^(k+1), with the V terms summing to a multiple of 3. Conversely any U,V in the displayed box reconstruct b,c in the correct input residue, and choosing the scale r_1 to hit d amounts to
```
 (r_1/r_0)² = d(r_0,b,c)/d.
```
Both d-values have valuation one whenever the marked unit triple is on this divisor branch; their difference is divisible by 3^(k+1). Therefore the quotient is 1 mod 3^k, giving a unique square root in the fixed scale ball. This proves the formula on the v_3(d_0)=1 branch, and for k=1 one restricts explicitly to v_3(d)=1. It preserves the initial mark, not just the ratio residue.

## Classification of the height image

Let j=v_3(2(U_0²+3V_0²)), allowing infinity. If j<2k, changing U to U_* cannot affect j. Put m=floor(j/2). The exact height image is the one ball
```
 9+2(U_*²+3V_0²) + 3^(k+1+m) Z_3.
```
For even j, the U term has valuation m<k and its leading variation has valuation k+1+m, which is no larger than the V variation. For odd j, the V term gives that same height depth and the U variation is deeper. Dividing the leading variable's output increment by 3^(k+1+m) gives a unit linear term plus a 3-divisible quadratic, so that variation covers the entire ball by Hensel. This extends the linear-height test into j≥k, all the way to j=2k−1.

If j≥2k, then both U_0 and V_0 are divisible by 3^k, and we may choose the representative exactly balanced, b=c=1 and d_0=3/r_0². Now write u=U/3^k, v=V/3^k. The residue of u is fixed by the displayed divisor read, but v is unrestricted. If u≠0 mod 3, the exact height shifts are all numbers of valuation 2k and leading ternary digit 2. If u=0 mod 3, they are zero and all numbers of valuation at least 2k+1 and leading digit 2. These are exact sets, by using either u or v alone for the square-root lift. In particular the balanced box really reads a ramified norm rather than a linear ball, and this change is forced by the fixed marked divisor digit.
