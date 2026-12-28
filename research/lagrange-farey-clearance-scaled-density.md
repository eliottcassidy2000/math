# The scaled consecutive-speed clearance law

Let U be uniform on the unit circle and Y_N=N min_{1≤v≤N}||vU||. From the [exact Farey tent law](https://github.com/eliottcassidy2000/each-problem/commit/9d231fe4009f1579cdc18df633db8fc895c4024c), Y_N converges in total variation, with a uniform density error O(log²(2N)/N). The limiting density is
```
12/π²                                  0<y≤1/2
(12/π²) r(1−log r), r=1/y−1            1/2<y<1
0                                     otherwise.
```
The first two limiting moments are 6 log(2)/π² and (1+2 log(2))/π². This is a reference distribution for consecutive speeds alone.

## Proof and uniform error

Each ordered coprime denominator pair (u,v) in [1,N]² with u+v>N contributes a uniform law on [0,N/(u+v)] of mass 1/(uv). This gives the a.e. density
```
f_N(y) = (2/N) Σ 1/u,
```
summing over the indicated coprime pairs with u+v≤N/y, by symmetry. For 0<y<1 set s=min(2,1/y), r=s−1. Möbius inversion of the coprime condition gives
```
f_N(y) = (2/N) Σ_{d≤N} μ(d)/d · Σ_{1≤a,b≤M; M<a+b≤sM} 1/a,
M=N/d.
```
For fixed a the admissible interval for b has length min(a,rM); counting its integers incurs error ≤2 regardless of s or whether M is integral. Thus the inner sum differs by at most 2H_floor(M) from Σ_{a≤M} min(1,rM/a). The function min(1,r/x) is nonincreasing in x and bounded by 1. Its Riemann sum at a/M differs from M times its integral over [0,1] by at most 2, including the incomplete cell. The integral is r(1−log r), with the endpoint r=0 read by continuity. Substitute into the sum, use Σ μ(d)/d²=6/π², and bound the omitted tail by 1/N. For an a.e. representative one may take
```
||f_N−f||∞ ≤ (4/N)(H_N²+H_N)+2/N.
```
Both densities are supported on [0,1], proving the asserted total variation rate. The same error controls CDFs and bounded moment tests. For the moment constants use the integral
```
E[Y^k] = 12/[π²(k+1)] · ∫_0^1 (−log r)/(1+r)^(k+1) dr
```
from the limiting mixture (or integration of the density). Integration by parts gives log 2 at k=1 and (log 2)/2+1/4 at k=2. At N=400 exact tent weights evaluated numerically give first and second moments 0.4211936386 and 0.2415646894, against the limits 0.4213829566 and 0.2417821692; the arithmetic proof, not these checks, gives convergence.

Connections: [finite Farey collar arithmetic](https://github.com/eliottcassidy2000/each-problem/commit/4e8f03fc9c3b3852a49336fe200d23d88a44100d) isolates the disjoint low-height shelf and its Möbius error, while here the moving triangle gives the entire density; [shifted-grid histogram envelope](https://github.com/eliottcassidy2000/each-problem/commit/42f32f58cd86a31c424617c4f9ff387f56ed97ee) similarly needs the whole low tail instead of one moment; [AP Fourier–Riesz integration](https://github.com/eliottcassidy2000/each-problem/commit/489a6376d0ed196dfd88fe11b81151167b1bfbe8) keeps absolute positions that this density intentionally forgets. No transfer to general speed lists or their intersections is asserted.
