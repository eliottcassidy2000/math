# The all-grade literal unit ladder has two aperture limits

The [all-grade centered join](https://github.com/eliottcassidy2000/math/blob/41ec479daf69e1170e7e48fbfe2b7ebb4f2c716f/research/gilbreath-literal-newton-unit-all-grades-optimal-support.md) realizes a literal +1 with 2^r flips and bounds its span by exp(O(3^(r/2))). Its span has a sharper asymptotic: if W_r is the span of **either** mask in that specific pair at grade r, then
```
W_(r+2) / W_r^3  →  1/3.
```
The even and odd grade subsequences have different normalized logs. In natural logarithms, with the grade index starting at 8 and 9 respectively,
```
log W_(8+2k) = α_even · 3^k + (log 3)/2 + o(1),
log W_(9+2k) = α_odd  · 3^k + (log 3)/2 + o(1),
α_even ≈ 55.894230,   α_odd ≈ 107.302526.
```
In particular adjacent log-spans grow by alternating factors about 1.919742 and 1.562710. This is an aperture analysis of the published recursion, not a lower bound for all literal units.

## Derivation from the exact centered recurrence

Use j=r−6, and let R_j,N_j,T_j be the source's norm scale and two jet magnitudes. Its identities give R_(j+1)=4N_j and N_(j+1)=T_j. Its cubic formula, with the coefficient norm bound, is more precise than the inequality [N_j³, 2N_j³]:
```
|N_(j+2) − (4/3)N_j³| ≤ 16 R_j⁴ + 8 N_j R_j² + N_j/3.
```
Divide by N_j³ and use N_j²≥2R_j³. The relative-to-N_j³ error is at most 16/(2^(3/2)√R_j) + 4/R_j + 1/(6 R_j³), tending to zero. In the join at grade 6+j, opposite parent supports are at distance N_(j−1)+O(R_(j−1)+1) from zero, because their preceding common recentering was by an address of magnitude N_(j−1). Translation of the children does not affect diameter. Thus
```
W_(7+j) = 2 N_(j−1) + O(R_(j−1)+1),  j≥1.
```
The error is o(N_(j−1)) by the invariant. The factor 2 in the span turns the jet's cubic constant 4/3 into the span's cubic constant 1/3.

For a parity subsequence, subtract (log 3)/2 from each log-span. The recursion is then y_(k+1)=3 y_k+o(1). Telescoping shows y_k/3^k converges to α; the residual after subtracting α 3^k is the geometric weighted tail of the o(1) errors, so it is o(1), not merely o(3^k).

For the constants it is convenient to telescope directly on the jet scale. Put θ_j=N_(j+2)/N_j³. Then
```
α_even = log N_0 + Σ_(j≥0) 3^(-j-1) log θ_(2j),
α_odd  = log N_1 + Σ_(j≥0) 3^(-j-1) log θ_(2j+1).
```
In the source R_0=10^16, and the invariant makes R_j increase. The preceding error bound gives |θ_j−4/3|<6·10^−8 uniformly. Thus replacing every θ_j by 4/3 in either series introduces less than 3·10^−8 error. Substituting the exact seed values N_0=16820804410392965157960538521600/10321920 and N_1=6418871206124084152316743963610907367848522783424512000/185794560 gives the displayed approximations. In particular the two limits are not a single one-step geometric rate.

This identifies how the recursion spends space to keep the physical support disjoint. It does not make that aperture necessary for another construction and does not settle an actual prime tape.
