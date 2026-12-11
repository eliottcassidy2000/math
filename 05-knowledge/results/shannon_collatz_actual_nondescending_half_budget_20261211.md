# No-descent feedback raises the necessary first-half budget to 6 log 2 log 3

For the shortcut Collatz map, let j be the first time the multiplicative coefficient 3^o/2^j falls strictly below 1/2 (if it ever does). If a positive integer seed n has **not descended at any time through j**, then, along any sequence of such seeds tending to infinity,
```
j ≥ (6 ln(2) ln(3) − o(1)) n ≈ 4.569 n.
```
Unlike the previous 3 ln(3) bound from maximizing carry under half-slope survival only, this uses the actual no-descent inequality at every prefix. In fact the constant is sharp if one allows formal choices of odd/even branches subject to the same exact affine inequalities but does not require the choices to be the binary address of n. The result does not assert a first-half crossing exists, or rule out one after this budget.

## Coupled carry and phase

At step i with k odd steps so far, write r_i=2^i/3^k and x_i=(n+C_k)/r_i. The prefix carry C_k is unchanged by even steps; an odd step at i adds r_i/3. Put β=log₂ 3 and y_k=log₂(1+C_k/n). Non-descent up to that odd step gives
```
i−kβ ≤ y_k,
r_i/(1+C_k/n) ≤ 2^(−{kβ+y_k}).
```
The second inequality preserves the integral step clock i rather than bounding it by a continuous time. Consequently
```
0 ≤ y_(k+1)−y_k
  ≤ log₂(1 + 2^(−{kβ+y_k})/(3n))
  ≤ 2^(−{kβ+y_k})/(3n ln 2).
```
At the first half crossing itself, r_j>2, so failure to descend implies y_m>1 where m is the number of odd steps by j. Since the crossing is an even step, 2<r_j≤4, hence j=βm+O(1).

## Average phase, uniform in the moving offset

It suffices to treat j/n bounded, since unbounded ratios cannot violate the lower bound. Then m=O(n); also m≥3n ln 2 by summing the individual increment cap. Split the k range into blocks of length L=floor(√n). The y offset changes by O(L/n) on any block. The function f(t)=2^(−{t}) on the circle has one jump and is Lipschitz off the jump. Replacing the offset by its value at the block start costs O(L/n) per term except within O(L/n) of the jump. For the irrational rotation by β, discrepancy of a block of length L tends to zero uniformly over circular intervals and the starting phase. One proof is uniform convergence for each trigonometric polynomial by a geometric sum, followed by upper and lower continuous approximations of a fixed grid of intervals; arbitrary intervals follow by refining the grid. Thus the exceptional fraction is o(1), uniformly. The same argument averages f to integral_0^1 2^(−t)dt=1/(2 ln 2). The remainder block is o(m). We conclude
```
1 < y_m ≤ (1/(2 ln 2) + o(1)) m/(3n ln 2).
```
Therefore m≥(6(ln 2)^2−o(1))n and multiplication by β gives the result.

## Sharp formal guard: no information about the congruence was used

On positive real states starting at n, allow either x↦x/2 or x↦(3x+1)/2 regardless of parity. Choose the even branch whenever it keeps the state at least n; otherwise choose odd. All states stay ≥n. Each pre-odd r_i is the largest allowed clock power (starting at r=1 and doubling on the even stretches), so i=floor(kβ+y_k) and the phase inequality is equality. For each fixed k=O(n) the logarithm expansion and the same moving-offset average give y_k=k/(6n(ln 2)^2)+o(1) when k is comparable to n. Once y reaches 1+ε, within a bounded number of subsequent odd-step phases the fractional part is <ε/2: an irrational rotation has a finite uniform hitting bound for an interval of positive length, and the offset changes by O(1/n) over that many steps. Then r_i>2. The earliest half crossing along this rule is therefore no later than (6 ln 2 ln 3+o(1))n, by letting ε decrease after taking n to infinity. Its lower bound is the same proof as above.

So a stronger leading constant, or a true bound that forces descent, must spend additional information restricting which phase choices actually lift to the same positive binary address. The affine budget alone is now optimized. This is separate from the structural Chan–Pak port restriction and does not supply a conjectural absolute-shtuka object.
