# Split-prime counting saves half the logarithmic loss for the four-ramp norm mark

[Euler’s ideal count](https://github.com/eliottcassidy2000/abstract-structures/blob/9023fb9d68a12017a20c6aae3026d92a10438deb/cards/marked-ray-escape/gilbreath-four-ramp-all-norm-orbit-deficit.md) includes every integral mark w²+v²=2a² in the two-equal-peak four-ramp geometry. Its cap coverage bound O(d² log²(2d)) can be sharpened to **O(d² log(2d))**. Thus every sufficiently large dyadic cap interval contains a cap whose deficit from 2B is **at least a constant times sqrt(B/log B)**, even with all such norm marks allowed. The O(sqrt(B)) constructive upper bound is unchanged. This does not give a deficit lower bound when a different norm, different peaks, or a genuinely different admissibility scheme is allowed.

## Exact mean of the ideal budget

Let g(v) count ideals of norm v² in Z[sqrt(2)]. With χ=χ₈ the real primitive character, a split p^e parallel to v yields 2e+1 choices, an inert p^e gives one, and the ramified prime 2 gives one. The local series for g at p is (1+x)/(1−x)² in the split case, (1−x)^−1 otherwise. Thus in Re(s)>1,
```
sum g(v)/v^s = ζ(s)^2 L(s,χ) / [ζ(2s)(1+2^(−s))].
```
The crucial fact is that the weight 2e+1 occurs **only** at split primes; replacing it by a three-divisor bound at every prime loses one logarithm in the mean.

A direct real-variable proof suffices. Set r(n)=sum_{d|n}χ(d), so r(n)≥0. Because the partial sums of χ are bounded, the Dirichlet hyperbola identity gives
```
R(Y)=sum_{n≤Y} r(n) = L(1,χ)Y + O(sqrt(Y)).
```
For example, sum χ(d) floor(Y/d) for d≤sqrt(Y), and interchange divisors in the complementary portion, whose inner character sums are uniformly bounded. The full count of marked ideals can be estimated using g≤1*r prime-power-wise, giving sum_{v≤Y}g(v)≪Y log(2Y).

There is also a genuine two-term asymptotic for this ideal budget. Put L=L(1,χ) and define gamma_r by sum_{n≤Y}r(n)/n=L log Y+gamma_r+O(Y^−1/2), which follows by partial summation. Hyperbola once more gives
```
sum_{n≤Y}(1*r)(n)= L Y log Y + [gamma_r+(gamma−1)L]Y + O(Y^(3/4)).
```
Indeed split both variables at sqrt(Y), sum the two truncated harmonic expressions, and subtract floor(sqrt(Y))R(sqrt(Y)); the summed remainder is O(sqrt(Y) sum_{n≤sqrt(Y)} n^−1/2). Multiply by the remaining Dirichlet factor H(s)=(1−2^−s)∏_{p odd}(1−p^−2s). Its coefficients are h(u²)=μ(u), h(2u²)=−μ(u) for odd u, and zero otherwise. They are absolutely summable against n^−3/4. Convolution therefore yields
```
sum_{v≤Y} g(v)= κ Y log Y + c Y + O(Y^(3/4)),
κ = L H(1)=2 L(1,χ₈)/(3 ζ(2))>0.
```
Here c=[gamma_r+(gamma−1)L]H(1)+L H′(1). Truncating the constant series costs O(sqrt(Y)log Y) because h is supported on squares and twice squares. Positivity of L follows even by grouping each period of χ into 1/(8k+1)−1/(8k+3)−1/(8k+5)+1/(8k+7)>0. This asymptotic is for **ideals**, not an independence model for actual caps.

## Convert ideal count to a strict dyadic cap gap

Write B=2X, with N≤X≤2N, and let Δ=4(X−a)+2v+2. If Δ≤d≤N/2 then v≤d/2 and a is comparable to N. As in Euler’s argument, for each of the g(v) ideals there are O(1) generators w+a sqrt(2) in the relevant positive real interval: the quotient of any two eligible generators is a unit bounded above and below by absolute constants, and so is its conjugate. Thus the number of distinct possible peaks a is O(d log(2d)). Each peak covers at most O(d) integral X. Choose d=c₀ sqrt(N/log N) with c₀ sufficiently small to leave a positive fraction of the interval uncovered. This use of the count neither assumes independence of peaks nor needs the small-wheel restrictions; requiring those restrictions only reduces the covered set.
