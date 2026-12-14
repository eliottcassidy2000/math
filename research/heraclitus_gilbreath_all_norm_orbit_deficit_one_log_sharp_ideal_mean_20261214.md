# Split-prime statistics save a logarithm in the full four-ramp norm count

The [all-orbit deficit bound](https://github.com/eliottcassidy2000/abstract-structures/blob/9023fb9d68a12017a20c6aae3026d92a10438deb/cards/marked-ray-escape/gilbreath-four-ramp-all-norm-orbit-deficit.md) upper-bounds the number of eligible ideal orbits for valley v by the integer divisor function of v². Keeping the splitting type removes one logarithm. In particular, write the full gap cap as B=2X with N≤X≤2N, and restrict to the two-equal-peak, unit-outer-floor four-ramp norm template
```
w²+v²=2a²,  1≤v<a≤X,
deficit Δ=4(X−a)+2v+2.
```
For 1≤d≤N/2 the number of integer X admitting any such mark of deficit at most d is at most
```
(C/16) d² log d + O(d²),
C = 4 log(1+√2)/(π²√2) = 0.2525836760…
```
uniformly in N. There are therefore caps in every large dyadic interval with deficit **Ω(√(B/log B))**, stronger than Ω(√B/log B). This is an obstruction to one norm template, even *before* the wheel constraints; it is not an upper bound for all admissible ramps.

## Exact orbit-count mean

Let f(v) count integral ideals of norm v² in Z[√2]. This is the norm-Euclidean ring used in the earlier argument. For each p^e exactly dividing v, the local factor is 2e+1 if p splits and 1 if p is inert or ramified. Let χ be the real character modulo 8, taking +1 at 1,7, −1 at 3,5, and zero on even numbers. The Euler-factor identity is
```
sum_{v≥1} f(v)/v^s = ζ(s)² L(s,χ) / ((1+2^(-s)) ζ(2s)),  Re(s)>1.
```
At odd split primes the Euler series is (1+t)/(1−t)² for t=p^(-s); at odd inert primes it is 1/(1−t). The ratio to the ζ²L factor is 1−t² in both cases, while the ratio at 2 is 1−t. This distinction, lost in the τ(v²) bound, changes the exponent of the logarithm.

For a direct mean estimate, bounded partial sums of χ and the divisor hyperbola give sum_{j≤x}(1*χ)(j)=L(1,χ)x+O(√x). Convolve once more with 1 to get L(1,χ)x log x+O(x): the accumulated error is at most a constant times √x sum_{j≤x}j^(-1/2)=O(x). The remaining factor 1/((1+2^(-s))ζ(2s)) has coefficients absolutely summable with weight n^(-σ) for any σ>1/2 (expand the geometric series at 2 and the Möbius square series). Convolution and a tail estimate thus give
```
sum_{v≤x} f(v) = C x log x + O(x).
```
Indeed C=L(1,χ)/((1+1/2)ζ(2)). Integrating the period-eight generating function gives L(1,χ)=∫₀¹(1−t²)/(1+t⁴) dt=log(1+√2)/√2. The integral is evaluated by differentiating arctanh(√2 t/(1+t²)). The first 1,000 coefficients agree by direct factorization and the convolution identity.

## Counting cap coverage with the correct window width

For a qualifying mark take w≥0 and α=w+a√2. Then α lies between 7√2 N/8 and 4√2 N. Two eligible generators of an ideal have ratio a positive norm-1 unit. The smallest possible such unit strictly above 1 is 3+2√2: its integral first coordinate is at least 3, since coordinate 2 cannot solve x²−2y²=1. The displayed interval has ratio 32/7<3+2√2, hence each ideal contributes **at most one** qualifying half-peak for fixed v across the entire dyadic cap interval.

A given half-peak covers at most (d−2v)/4+1 integer half-caps. Summing this without treating coverage intervals as independent gives at most
```
(1/2) integral_0^(d/2) [sum_{v≤t} f(v)] dt + O(d log(2d))
  = (C/16) d² log d + O(d²).
```
For d=c√(N/log N), this is at most (Cc²/32+o(1))N. Any fixed c<√(32/C) therefore misses at least one half-cap for large N. No approximation by a single Pell orbit is used.

The wider archive connection is to the [Berggren–Richelot local filter](https://github.com/eliottcassidy2000/math/blob/c731d01ff7e69f86bb2fca626851bdd39a0879e8/05-knowledge/results/pollock_ogg_richelot_golden_reduction_20261126/README.md): local behavior must be retained before summing a global budget. Here splitting removes a full divergent harmonic factor; it is not just a change in the leading numerical constant.
