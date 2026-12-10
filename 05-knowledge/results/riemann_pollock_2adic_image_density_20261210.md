# The Pollock joint image has 2-adic measure 46/93

Let I be the image in Z_2² of the normalized moments A=Σy_i²/2 and B=Σy_i³/6 on five offsets of sum zero. Let d_N be the fraction of residue pairs modulo 2^N that actually lift to I. The [exact discriminant test](https://github.com/eliottcassidy2000/math/commit/287c71d92bf977872b6eb749ebed5fc33dc37e52) gives
`μ(I)=46/93`
for normalized product Haar measure, and the finite-resolution correction is
`d_N = 46/93 + c_N·2^(−N) + O(2^(−5N/3)),`
where c_N=1/10 for even N and 23/120 for odd N. Thus finite screens approach the same measure at different even and odd rates. This counts joint moment pairs, not tuples representing a pair and not represented tetrahedral sums.

## Primitive mass

The primitive admissible region is a disjoint union of these five cases:

| Case | Measure |
|---|---:|
| A−2B≡1 mod 4 | 1/4 |
| B odd and A−2B≡2 mod 4 | 1/8 |
| B even and A−2B≡2 mod 8 | 1/16 |
| 4 divides B and 3A−10+2B≡0 mod 16 | 1/64 |
| v₂(B)=1 and A−2B≡6 mod 8, subject to the discriminant exclusion | 5/192 |

In the last row, put B=−10c³ with odd c and D=A−10c². Before the discriminant restriction the measure is 1/32. For fixed B, D ranges uniformly in 8Z_2. The excluded valuations are v₂(D)=3,5,7,… with one forbidden odd part modulo 8 for each (5 at valuation 3, 1 at the rest). These valuation shells together occupy 2/3 of 8Z_2; the forbidden residue takes 1/4 of each. Hence the surviving fraction is 5/6 and the final row has measure 5/192.

The five measures sum to 23/48. Every imprimitive tuple divides by 2, rescaling (A,B) by (4,8); the image of that branch is disjoint from the five cases, which never have 4|A and 8|B together. The scaling multiplier of Haar measure is 1/32. Summing the disjoint classes gives (23/48)/(1−1/32)=46/93.

## What survives a finite precision screen

First look at the primitive image with rectangular resolution, A modulo 2^a and B modulo 2^b, a≥4 and b≥3. The first four rows are fully decided. In the last row, B determines c modulo 2^(b−1). When c varies within that coset, 10c² fills one coset modulo 2^(b+1): substituting c=c₀+2^(b−1)z makes the quotient of 10c²−10c₀² by 2^(b+1) equal to 5(c₀z+2^(b−2)z²), a bijection of Z_2 by its odd derivative and bijective reduction. Thus D is known exactly to precision M=min(a,b+1), and every refinement of D at that precision is possible within the given input rectangle.

The forbidden residue at valuation v∈{3,5,7,…} is forced exactly when v+3≤M. If the precision does not force it, some extension is allowed: either the odd part can be changed, or the residue is zero and can be completed to D=0. The projected primitive image therefore has normalized measure
`23/48 + E_M,   E_M = Σ_{v≥3 odd, v+3>M} 2^(−v−5).`
The factor 2^(−v−5) is the measure of the one forbidden D-congruence times the 1/4 measure of v₂(B)=1. For M≥5,
`E_M = 2^(−M)·(1/12 if M is even; 1/6 if M is odd).`

Under j common divisions by 2 of the offsets, the rectangular precisions are a=N−2j and b=N−3j, and the scale weight is 32^(−j). As long as a≥4 and b≥3, the primitive projection is disjoint from all deeper images because 4|A,8|B is entirely visible at that precision. Thus d_N−μ(I) is the sum of 32^(−j)E_M over those levels, plus an error O(2^(−5N/3)) from the unresolved deepest levels. Indeed the first unresolved j is N/3+O(1), whose entire ambient cylinder has measure 32^(−j). The same error allows extending the geometric sums beyond the depths with M≥5.

Here M=N when j=0 and M=N−3j+1 for j≥1. After factoring out 2^(−N), the first term contributes 1/12 or 1/6 by the parity of N, and the rest is half the sum of 4^(−j) times the corresponding parity constants for N−3j+1. Since ∑_{j≥1 odd}4^(−j)=4/15 and ∑_{j≥2 even}4^(−j)=1/15, the exact leading constants are 1/10 and 23/120 as claimed.

Independent finite check: enumerate sorted y_i residues modulo 2^(N+1), with the sum constraint determining the fifth. Adding a multiple of 2^(N+1) to make the sum zero does not alter A or B modulo 2^N. This yields respectively 9, 34, 129, 514, and 2034 attainable pairs for N=2,3,4,5,6.
