# Any positive Collatz coefficient survivor must spend a majority above the two lowest heights

Use the shortcut T(n)=n/2 for even n and (3n+1)/2 for odd n. We extend the [exact first-crossing carry and continued-fraction filter](shannon_collatz_first_crossing_exact_carry_and_convergents_20261212.md). These are exact restrictions, not a proof that every seed has a first crossing.

Assume a positive orbit has no coefficient crossing, so r_t=2^t/3^(o_t)<1 for all t≥1, where o_t counts odd steps by time t. Set α=log_3 2, h_t=o_t−floor(αt)−1≥0 and r*_t=3^({αt}−1); then r_t=r*_t 3^(−h_t). The exact transport gives
```
r_t(4T^t(n)+1) = 4n+1 + Σ_(v<t) r_v .
```
The positive iterates are distinct. A repeated value would give a positive cycle whose affine multiplier is strictly smaller than one, since its nonzero additive carry must be paid. The all-even case cannot be a positive cycle. Repeating that multiplier would make the coefficient cross.

Put S_N=Σ_(t<N)r_t and R=limsup S_N/N. For h_t≤H, r_t≥3^(−H−1), and these distinct positive integer values are at most 3^(H+1)(4n+1+S_N)/4. Their upper asymptotic density is at most 3^(H+1)R/4. Also, among phases {αt}, any set of upper density u has normalized r* sum at most B(u)=(1−3^(−u))/log3 by equidistribution and selection of the top u fraction.

**The odd guard.** At a flat site h_t=0 with r*_t≥1/2, the staircase increments next, so the next step must be odd. For each z∈[1/2,1], flat sites with r*_t≥z therefore give distinct odd values of T^t(n) at most (4n+1+S_N)/(4z). Their density is at most R/(8z). The count estimate is uniform up to an O_n(1/N) error. Layer cake, with the crude flat density bound 3R/4 at the base, gives
```
limsup avg r*_t·1_(h_t=0) ≤ 3R/8 + R log(2)/8.
```
Use 3^(−h)≤1/9+(2/9)1_(h≤1)+(2/3)1_(h=0) to conclude
```
R ≤ 2/(27 log3) + (2/9)B(min(1,9R/4)) + (3+log2)R/12.
```
The right side minus R is strictly decreasing (its derivative before the cap is at most 1/2+(3+log2)/12−1<0). At R=2/9 the right side is below .22149 by log3>1.098, log2<.694, and 1−1/sqrt3<.423. Thus R<2/9 and the upper density of h≤1 is below one half. The numerical bound from the unique root is R≈.21995322, giving lower density about .5051 for h≥2. An orbit constrained to the two lowest heights, even at all but a zero-density set of times, cannot be an actual positive integer survivor. Higher-height survivors remain unexcluded.

## Finite first crossings: words in a carry tube

If a first coefficient crossing does occur at time j, write T^j(n)=(n+s)/r, r=r_j>1, with maximal carry s_max from the lowest staircase and M=s_max/(r−1). The exact difference is
```
4(s_max−s) = Σ_(1≤t<j) r*_t (1−3^(−h_t)).
```
Each elevated site costs at least 2/9 on the right, so a missed descent uses at most 18(r−1)(M−n) elevated sites. If less than one site is allowed, the entire word is forced. For a prescribed set of k elevated sites in m runs, the two boundary parity bits of each run are forced, and only k−m internal bits can vary. Thus the word count with at most K elevated sites is bounded by
```
1 + Σ_(k=1)^K Σ_(m=1)^k binom(k−1,m−1) binom(j−k,m) 2^(k−m).
```
For a singleton elevated site the only possible change is an adjacent 01→10 switch, costing r*_t/6 in s. A bounded seed interval of length less than 2^b, with b≤j, needs only the first b parity bits to select at most one integer per cylinder before evaluating its full carry. This is a sharper search at bounded first-crossing horizons, not an argument that all horizons are bounded.
