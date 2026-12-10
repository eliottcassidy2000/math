# A phase-pair collision bound takes the Pollock height count to every power below 1/5

Use the [quarter-pair height family](https://github.com/eliottcassidy2000/math/commit/d370b8393e186d8df662e75d3a83ec06a3d8a34b) with A=16, B=9, h=2^s b and s fixed in {3,5,6}. Let R(h) count all admissible phases modulo 8b. If the linear phase moment over the chosen slice is Σ_(h≤Y) R(h)~C_s Y, the number of realizable pairs (h,M) with h≤Y and M≤X is asymptotic to

    6 C_s · 2^(s−2) · (4/25)^(1/6) · (XY)^(1/6)

for every fixed Y=X^η with 0<η<1/5. This improves the [1/8 range from uniform separation](https://github.com/eliottcassidy2000/math/commit/b7a88e310dc99c8aa6d5f1acbeac9e92ee1eb585). The asymptotic applies both to the prime-to-3 slice and to all b odd, and the latter retains exactly twice the former leading constant. The difference is that one can *count* the exceptional collisions rather than throw away the range in which a collision is possible.

## One sum per pair of phases

Center the exact height polynomial at w=z−5h/6. Then M_h(z)=F_h(w)/(4h), and the centered cubic inside F_h is

    Q_h(z)=−5w³+P_h w+K_h,
    P_h=64+5h²/12,    K_h=144+152h/3+13h³/108.

Thus F_h has leading term 25w^6, no term in degree five, and odd part

    −10K_h w³+(2K_h P_h−2h/3)w.

On either branch w=±x, x≥Ch, the derivative of F_h(±x) with respect to x is comparable to x⁵ for sufficiently large fixed C. This follows from the leading term and the coefficient bounds O(h^(6−j)) in degree j. Representations at these parameters have positive indices: M_h is comparable to x⁶/h while the offsets are O(x³), and C may be enlarged uniformly. The inner segment |w|<Ch contains O(R(h)) admissible parameters, since 8b is comparable to h.

If w₊=x and w₋=−y give equal heights with x,y≥Ch, compare the sextics at the smaller radius and apply the mean value theorem on the other branch. The twice-odd equal-radius difference is O(h³r³) at radius r≥Ch. Therefore

    |x−y| ≪ h³/min(x,y)² ≪ h/C².

The integer S=z₊+z₋ then lies in an interval of length O(h/C²) centered at 5h/3. Choose C so the interval is shorter than the phase period 8b. Each ordered pair of admissible residue classes prescribes S modulo 8b and hence contributes at most one candidate sum.

For each S, the equation M_h(z)=M_h(S−z) has degree at most five. It is not an identity: the centered reflection w↦(S−5h/3)−w changes the degree-five coefficient unless S=5h/3, and in that case the explicit odd part is nonzero. There are at most five collisions for each candidate sum. We obtain O(R(h)²) collisions on the two tails, with no assumption on the divisibility of h by 3 in this step. Same-branch collisions are already excluded by monotonicity.

## Counting heights

The far endpoint in either direction at height X is at |z|=(4hX/25)^(1/6)+O(h) and lies far past Ch uniformly for h≤X^η with η<1/5. Counting each progression on both tails and accounting for collisions and the inner segment gives

    2^(s−2)(4/25)^(1/6) X^(1/6) R(h)h^(−5/6) + O(R(h)+R(h)²)

distinct heights on plane h. The [prime-power phase census](https://github.com/eliottcassidy2000/math/commit/3b63fa6a2e678148f68a866f2d28a708a0d0d386) bounds R(h) by a constant times 6^ω(h), because the good-prime weight is at most six and the finite bad-prime factors are bounded. In particular the total error is O_ε(Y^(1+ε)), negligible against (XY)^(1/6) whenever η<1/5 after choosing ε small. Partial summation supplies ΣR(h)h^(−5/6)~6C_s Y^(1/6).

The included 3-adic moment multiplies C_s by 1+1/3+5/9+2/18=2, as in the earlier extension. The proof counts marked height pairs in this one representation family, allowing the repeated index. At the critical scale Y comparable to X^(1/5), individual progression rounding need not be negligible; the argument makes no claim there.
