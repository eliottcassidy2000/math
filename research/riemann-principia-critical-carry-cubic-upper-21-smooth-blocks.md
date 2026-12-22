# Smooth carry blocks lower the critical integer cubic constant to 21

We prove limsup L_min(r)/r³ ≤ 21 for the unrestricted signed carry model, improving the [180 bound](https://github.com/eliottcassidy2000/math/blob/8af1d4a877ac51503534496bc74d15e06121d1c4/research/principia-critical-integer-carry-cubic-upper-180.md). The integer prefix, moment target, and [rounding of the quotient by (z−1)^r](https://github.com/eliottcassidy2000/math/blob/main/research/principia-critical-carry-integer-cubic-upper.md) are unchanged. This is a partial result on the signed finite model, not on the pinned phase or Collatz itself.

## Use the edge cost, not the cost of unrelated neighboring carries

As in the earlier notes set b=17^r, digit cap D=17b+65, a=64/81, and λ=ln(81/64). Use the same integer ramp, ending with y_s=0, with limsup s/r≤ln(17)/λ<12.1. Set h=1000, w=1,000,000, and make the tail of M=w ceiling(21r³/w) sites into blocks of length w. In each block use one independent real amplitude |u_j|≤.98b. Multiply it by a fixed trapezoid φ on the w integer sites: it starts and ends at zero, rises with increments at most 1/h, and is 1 except within h sites of the ends. Write A=sum φ≥.998w. At every tail edge, including joins and transitions between blocks,
```
|81y_i−64y_(i+1)| ≤ 17|y_i|+64|y_i−y_(i+1)|
                    ≤ .98(17+64/h)b < 17b.
```
This leaves a fixed fraction of b for rounding, unlike the coefficient-wise box that charges 145b for alternating extremal carries.

## These block averages still see all low-degree directions

Let p have degree <r and S be its maximum magnitude over the real tail interval, partitioned into w-long intervals with those integer sample sites. Let P_j be its φ-weighted average in interval j, and let g(t)=P_j on that interval. For any t in the interval, |p(t)−P_j|≤sqrt(w) ||p'||_(2,j), by the fundamental theorem of calculus and Cauchy–Schwarz. Thus ||p−g||₂≤w||p'||₂. The scaled Legendre basis gives ||p'||₂≤O(r²/M)||p||₂: on [−1,1] the derivative of P_k has squared L² norm k(k+1), and summing the squares of the derivatives of the normalized basis vectors bounds the squared operator norm by O(r⁴). The norm formula also follows by integration by parts: the expansion of P_k' has coefficient 2j+1 on P_j whenever j<k and k−j is odd, and zero otherwise. Consequently ||p||₂≤(1+o(1))||g||₂, uniformly in p (w is fixed).

The usual evaluation kernel bound gives S²≤(r²/M)||p||₂². Also ||g||₂²=w sum |P_j|²≤w S sum |P_j|. Combining,
```
S ≤ (1+o(1)) (r²/M) w sum |P_j|.
```

## Support test and exact rounding

At distance x left of the tail, extremality of Chebyshev gives |p|≤S cosh(2r sqrt(x/M)). For the ramp use |y_i|≤b and sum these bounds at the ramp sites, rather than multiplying the largest one by the whole ramp length. The exterior signed geometric target contributes O(b S) by the same λ/2 argument as in the 180 note. After substitution of the evaluation bound, the target functional divided by b w sum |P_j| has limsup at most
```
integral_0^(12.1/21) cosh(2 sqrt(v)) dv < .96.
```
Indeed the Taylor series starts v+v²+(2/9)v³+(1/45)v⁴, where v=12.1/21<.577, and the remaining positive terms are less than .001 by consecutive-term ratios. The support function of the trapezoid amplitude box divided by the same denominator is .98 A/w≥.97804. The strict inequality gives a real tail with exactly the required r moments by convex separation. The entire tail, not each amplitude separately, is now rounded by the earlier Hasse-quotient lemma. It changes each carry by at most 2^(r−1), hence each digit by o(b), preserving the cap and moments. The total length is 21r³+O(r+w) and w is an absolute constant.

The new lever is to use slow variation only in the real lift, then spend a tiny part of the unused cap on unconstrained integer rounding. It does not establish the limiting coefficient or make the finite threshold small.
