# Full Pollock density covariance at every p-adic shift

Extend [Riemann's level-11 calculation](https://github.com/eliottcassidy2000/math/commit/cf77c5f24cd691caf8d598209eb3b74684bc75eb) to all shifts, including arbitrarily close approach to a critical shift and shift zero. Let p≥5 and both quadratic centers be units. Use the cubic target coordinate U=6M; write β for the local density in U, and f(x)=x³−x. For s∈Z_p, let N_k(s) count f(w)−f(v)=s modulo p^k, and N_0=1. Then the exact covariance for U uniform on Z_p is
```
Cov(β(U),β(U+s)) = Σ_(k≥1) p^(−2k)[N_k(s)/p^k − N_(k−1)(s)/p^(k−1)].
```
It is independent of the two unit centers. The k=1 term is (N_1−p)/p³. When s is nonzero and not critical mod p, N_1 is the same elliptic trace read as before, now on the shifted cubic family; every higher term vanishes.

**Fourier derivation.** The pushforward of Haar measure by f(w)+6Cx²+6Dy² has Fourier coefficient at a primitive character of conductor p^k equal to a cubic sum times two quadratic Gauss sums. Each normalized quadratic sum has squared absolute value p^(−k), hence the squared coefficient is the squared cubic sum times p^(−2k). This gives an L² density (the squared Fourier coefficients are summable). Character orthogonality applied to the cubic part, at conductor dividing p^k and then subtracting smaller conductors, gives N_k(s)/p^k−N_(k−1)(s)/p^(k−1). The shift sign is immaterial since the pair count is even in s.

**Closed singular correction.** For every ordered critical pair (a,b) in Z_p, 3a²=3b²=1, with f(a)−f(b)≡s mod p, set v=ord_p(s−f(a)+f(b)) and ε=χ(ab). Add to the first-layer answer
```
p^(−4) [(1−1/p) Σ_(j=0)^(v−2) (ε/p²)^j − p^(−1)(ε/p²)^(v−1)].
```
Use an empty sum when v=1; when v=∞ omit the last term and use the infinite geometric series. At v=1 the correction is −p^(−5), giving the previous exceptional 11 case for s=1. At the exact distinct-critical shift the correction instead is positive, p^(−4)(1−1/p)/(1−χ(−1)/p²).

Proof: smooth solution disks mod p contribute a constant to the normalized pair counts. A singular disk has first-layer contribution 1/p. In that disk set w=a+p x, v'=b+p y. The cubic Taylor terms can be removed by a unit square-root substitution on each p-adic axis, leaving 3a x²−3b y²=(s−f(a)+f(b))/p². For k≥2 the disk contributes zero if the numerator is not divisible by p²; otherwise the contribution is the normalized binary quadratic density at level k−2. Its conductor-j increment is ε^j p^(−j) c_(p^j)(q) for q=(s−f(a)+f(b))/p², where c is the Ramanujan sum. This follows by completing the quadratic Gauss sum separately in each coordinate: odd j contributes the determinant sign ε, even j contributes +1. The Ramanujan sum is p^(j−1)(p−1) when j≤ord_p q, −p^(j−1) when j=ord_p q+1, and zero thereafter. Substituting in the Fourier series gives the formula above.

As a check at shift zero, the ordinary conic off the diagonal gives N_1(0)=2p−1−χ(−3)−χ(3), and equal-critical pairs are split. Thus the variance multiplied by p³ is p−1−χ(−3)−χ(3)+(1+χ(3))/(p+1). Independent exact pair-count replay checked 267 instances through conductor p^4 for p=5,7,11,13,17,19,23, with ordinary and singular shifts at several depths. This recovers Frobenius/local statistics, not an integral representation or a Hodge line.
