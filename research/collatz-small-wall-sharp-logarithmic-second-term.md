# Exact logarithmic second term of the continuous Collatz escape rate

Kaczynski, 2026-12-21. Continuous fair-bit model only.

For E(x)=x/2, O(x)=(3x+1)/2, kill at x<=b; let R(b) be the exponential bit-time survival rate and F(b) the stationary CDF of the unrestricted chain. The new result is
```
1-R(b) = F(b)/2 + F(b)^2/4 * log_2(1/b) + O(b^2).
```
The error is uniform in dyadic phase. In particular the second term is strictly positive, of order b^2 log(1/b). It is the time cost of the forbidden long even runs, not an additional unexplained stationary-distribution error.

This strengthens [Erdos's quantitative entrance estimate](https://github.com/eliottcassidy2000/math/blob/91b9ca0ef21f5f623ec260961e06789d7fcef7d3/research/erdos-collatz-small-wall-leading-dyadic-escape-profile.md), which supplies an arithmetic interval-mass bound, and uses the exact [odd-epoch return kernel](https://github.com/eliottcassidy2000/math/blob/ea68350160b48a6a53397f9409a5f61b1f522176/research/shannon-collatz-small-wall-exact-entrance-escape-asymptotic.md). It answers the next-order question without approximating the stationary measure numerically.

## 1. Weighted perturbations are summable, not logarithmically accumulated

Observe y>=1/2 immediately after an odd bit. Put T_k(y)=1/2+(3/2)2^(-k)y, p_k=2^(-k-1), and P the probability kernel with these maps and weights. For q=1/2, theta=sum p_k ((3/2)2^(-k))^q<1. Let nu denote its stationary probability with finite q moment. For b<1/2 let
```
m(y)=ceil(log_2(y/b)), h_b(y)=2^(-m(y)), g_b(y)=h_b(y)/b.
```
Then 0<=g_b<=2, g_b is decreasing, and nu(h_b)=F(b). The cited integer-parity-spacing argument gives, uniformly in location, nu(I)<=C delta log(2/delta) for intervals of length delta<=1. For completeness it follows by conditioning on an unrestricted n-bit common initial height: endpoints with a fixed odd count have separation at least 2^(-n) since their integer offsets are distinct mod 2^n; summing over n+1 counts and choosing n=ceil(log_2(1/delta)) bounds stationary raw-bit interval mass. The post-odd law is the O-image of that stationary law.

Couple P^j(y,.) and nu with the same j geometric-run symbols. Their q-distance moment is <= C theta^j (1+y^q). For any threshold a, split the CDF discrepancy into displacement exceeding delta and stationary values within delta of a. With delta=theta^(j/(2q)), this bounds it by C gamma^j (1+y^q) for some fixed gamma<1 (absorb the factor j into the exponential). Since the total variation of the monotone function g_b is <=2, Stieltjes integration gives, uniformly in b,
```
|P^j g_b(y)-nu(g_b)| <= C gamma^j (1+y^q).
```
This is stronger than retaining only unweighted total variation of the last L steps.

For z=1+O(b), z>=1, define the killed and bit-discounted kernel
```
K(y,.)=sum_(k<m(y)) (z/2)^(k+1) delta_(T_k(y)).
```
Normalize successive measures eta_(n+1)=eta_n K/(eta_n K1), from a fixed post-odd height. Their q moments are uniformly bounded by the usual affine moment recursion: the slope moment tends to theta<1, the additive moment is bounded, and row masses are 1+O(b). Define the signed one-step perturbation d_n=eta_(n+1)-eta_n P. It has mass zero and
```
integral (1+y^q) d|d_n|(y) <= C b.
```
Indeed changing full geometric weights costs O(b)(1+x^q) from x (sum of k-dependent derivatives converges geometrically, even after multiplying by 1+T_k(x)^q). The deleted tail costs O(b) uniformly even in this weighted norm: k>=m(x) implies T_k(x)<=1/2+3b/2, and the tilted geometric tail is O(b), since ((1+Cb)/2)^m decreases and m>=log_2(1/(2b)). Finally normalization costs O(b) times the bounded q moment. Thus all constants are independent of n and dyadic phase.

Now use the exact measure telescope
```
eta_n = eta_0 P^n + sum_(j=0)^(n-1) d_j P^(n-1-j).
```
Each zero-mass d_j annihilates nu(g_b), so its contribution to the g_b expectation is bounded by C b gamma^(n-1-j), not C b. This geometric series sums to O(b); the initial term decays exponentially. Consequently for all sufficiently late n (at each fixed b)
```
eta_n(h_b) = F(b)+O(b^2).
```
All errors are independent of n thereafter. The old O(b^2 log(1/b)) error from a last-L-block total variation estimate is therefore removed from the distribution comparison.

## 2. The logarithm comes from the deleted bit length

Write d=z-1, A=z/(2-z), L=log_2(1/b). The exact row mass is
```
K1(y)=A(1-h_b(y) z^m(y)).
```
Uniformly in y>=1/2 and 0<=d<=Cb,
```
K1(y)=1+2d-h_b(y)-d L h_b(y)+O(b^2).
```
To see uniformity, m(y)-L differs from log_2 y by at most one. The product h_b(y)|m(y)-L| is O(b) because h_b(y)<=b/y and y>=1/2. Taylor's remainder in z^m is at most O(d^2 m^2 (1+d)^m). After multiplying by h_b, its supremum is O(b^3 L^2)=o(b^2), by geometric decay for m>=L-1. The other products involving A-1 cost O(b^2).

Taking eta_n expectations and using the summable perturbation estimate proves that the eventual successive mass ratios are
```
eta_n K1 = 1+2d-F(b)-d L F(b)+O(b^2).
```
Here F(b)=Theta(b). Set d_*=F(b)/2+F(b)^2 L/4. Then 2d_*-F(b)-d_* L F(b)=O(b^3 L^2)=o(b^2). At d=d_* +/- C' b^2, the mass ratios eventually stay below/above 1 by a fixed multiple of b^2 if C' is sufficiently large. This directly brackets the radius at each fixed b, not merely a finite-time Poisson approximation.

## 3. Convert back to bit time

For the original bit-time survival generating function from a fixed post-odd height, the exact decomposition into complete odd excursions and a trailing even run is
```
sum_(t>=0) z^t Q_t = sum_(n>=0) (K^n U)(y),
U(x)=sum_(0<=k<m(x)) (z/2)^k.
```
For these z the suffix factor U is bounded above and below by positive constants. Thus the previous geometric ratio test brackets the radius 1/R(b)=1+d_*+O(b^2). Reciprocal inversion gives the theorem. Fixed initial heights give the same rate by monotonicity and fixed all-odd prefixes, as in the existing scalar comparison. In particular along b=2^(-k)u, u in [1/4,1/2), writing a(u)=F(u)/(2u),
```
1-R(b)=a(u)b+a(u)^2 b^2 log_2(1/b)+O(b^2).
```

## Structural transfers

* The [operator-ring/Zeckendorf cylinder address](https://github.com/eliottcassidy2000/math/blob/23741b2528822e9a926de3052c8d103bc139b1cf/research/collatz-operator-ring-zeckendorf-cylinders-exact-moment-recurrence.md) provides rigid integer offsets even though the comparison is real-valued.
* The [Pell first-hit factorial-moment deficit](https://github.com/eliottcassidy2000/math/blob/92737bbbf945e4513fde5ffd926660a366249f98/research/shannon-erdos367-frozen-pell-clock-factorial-moment-deficit.md) sees a logarithmic exclusion length in a distinct clock. Here the exact forbidden geometric-tail length is the logarithm, whereas the effects of changing the surviving height register are summable.
* The [Gilbreath synchronized wheel-cut martingale](https://github.com/eliottcassidy2000/math/blob/1883e1f4033512bac4bd841adc4ad0215cfeba3f/research/gilbreath-synchronized-wheel-cut-martingale-and-exact-variance.md) suggests retaining signed, zero-mass discrepancies in the same frame before propagation. The telescoping identity here uses precisely that cancellation.

This does not show that any individual deterministic integer seed descends. It separates two distinct sources of error in the continuous comparison and extracts an exact second-order coefficient.