# A sharp one-eighth power at the fair-rejection phase transition

Read the [exchangeable shell optimum](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/exchangeable-apex-rejection-hamming-shells.md), [Euclid’s strict parity-floor prefactor](https://github.com/eliottcassidy2000/abstract-structures/commit/c5956d46e376eadb53f547525239aa70f0a597f2), and [Shannon’s flat three-tile peak](https://github.com/eliottcassidy2000/math/commit/f4428295308c49e1c6c3f9f88dde8f9b4c0178b8). This gives the sharp **polynomial order**, not the leading multiplicative constant. The rules are optimal offline, weight-preserving rejection rules, not AMM 12592 online stopping deadlines.

## Two conclusions

1. Fix a common bias p different from 1/2, put s=|1−2p|∈(0,1), and let n denote XOR marks and t spare marks. Throughout the critical window |t−s² n|≤B√n, with fixed B,
```
optimal rejection R(n,t,p) = Θ_(p,B)( n^(1/8) s^t ).
```
Thus the prefactor is not 1 on the boundary, though it tends to 1 in Euclid’s strictly subcritical regime.
2. On m independent three-mark AND tiles at fair bias, taking XOR of the tile outputs gives
```
optimal rejection R_m = Θ( m^(1/8) (3/4)^m ).
```
In both cases the quartically flat maximum fixes a frequency width m^(−1/4), but a nonzero cubic phase spreads the rounded shell around a window of size √m. Ignoring the phase loses the power of m.

## Why this is a shell rejection norm

For any fixed output on independent common-bias marks, layerwise fairness (at every bias) forces accepting equally many output-zero and output-one words at each Hamming weight. Pairing as many opposite colors as possible in each layer attains the limit. Thus optimal rejection is the sum of the absolute signed shell masses. The guarded-XOR polynomial is (q−pz)^n(q+pz)^t with q=1−p. For p<1/2, substitute z↦−z (leaves coefficient absolute values unchanged), and normalize by s^t to give F(z)=(q+pz)^n(q−pz)^t/s^t. For p>1/2, first complement all marks. For the fair triple tiles the signed polynomial is [(1+3z+3z²−z³)/8]^m, normalized below by (3/4)^m.

## Quartic damping and cubic oscillation give the power

Let H_N(θ) be the normalized polynomial on the unit circle, with integer Fourier coefficients a_k, scale N=n or m, and define the real center μ by H_N'(0)=iμ. In both models we will verify
```
|H_N(θ)| ≤ exp(C√N θ²−cN θ⁴)                  (−π≤θ≤π);
|(d/dθ−iμ) H_N(θ)| ≤ C(√N |θ|+N θ²)|H_N(θ)|   (near zero);
|(arg H_N)''(θ)| ≥ c′ N θ                       (θ∈[N^(−1/4),2N^(−1/4)]).
```
On that positive annulus |H_N| is bounded away from zero and infinity and its real modulus has bounded total variation. Off a fixed neighborhood, both H_N and its centered derivative are exponentially small (a factor O(N) for the derivative is harmless).

**Upper bound.** Put δ=N^(−1/4). Parseval gives Σ|a_k|²=O(δ) and Σ(k−μ)²|a_k|²=O(Nδ). For the latter, square the derivative bound and integrate using θ=δu: the term Nθ² is O(√N) at that scale and the Gaussian-bilinear term is smaller. The lattice sum Σ(1+(k−μ)²/N)^(−1)=O(√N). Weighted Cauchy–Schwarz gives Σ|a_k|=O(N^(1/4)δ^(1/2))=O(N^(1/8)).

**Lower bound.** Pick a smooth nonzero bump χ supported strictly inside [1,2], and let b_k be the Fourier coefficients of χ(θ/δ)H_N(θ). The localization operator has uniformly bounded coefficient ℓ¹ norm: its coefficients satisfy O(δ(1+|k|δ)^(−2)) by direct integration by parts. Hence ||b||₁≤C||a||₁. Parseval and the annulus lower bound give ||b||₂²≳δ. On that annulus the Fourier phase arg(H_N)−kθ has second derivative at least c′Nδ in magnitude, uniformly in k. The amplitude χ times the modulus has bounded total variation. The [second-derivative van der Corput estimate](https://www.math.ucla.edu/~tao/247b.1.07w/notes8.pdf) gives ||b||∞=O((Nδ)^(−1/2))=O(N^(−3/8)). Therefore ||a||₁≳||b||₁≥||b||₂²/||b||∞≳N^(1/8). Localizing on one side is important: a direct whole-circle coefficient bound at the cubic turning point would not give this lower bound.

## Verification for the two inputs

**Guarded XOR.** After complementing let s=q−p>0. Set y=2pq(1−cos θ). Then |H_n|²=(1−y)^n(1+y/s²)^t. On the full compact interval 0≤y≤4pq<1, the second derivative of the logarithm in y is at most −c n, uniformly for t≥0. Its first derivative at zero is −n+t/s²=O(√n). This gives the global bound in θ. The signed quadratic cumulant is κ₂=pq(n−t/s²)=O(√n) and κ₃=pq(ns−t/s³)=npq(s−1/s)+O(√n), so in the critical window the cubic coefficient does not vanish. The signed center is μ=np−tp/s. Taylor expansion, with all fixed-order derivatives O(n) near zero, gives the derivative bound, the required second derivative of the phase, and the bounded modulus above and below on the annulus. Differentiating the real log-modulus there gives O(n^(1/4)), hence bounded variation over length δ. The denominators q±pz are bounded away from zero on the circle because q>p, giving the derivative estimate off the neighborhood.

**Triple tiles.** Write P(z)=(1+3z+3z²−z³)/6, so H_m=P(e^(iθ))^m. With x=cos θ,
```
|P(e^(iθ))|² = 1 − (2/9)(1−x)²(x+2).
```
Thus zero is the unique modulus peak and its first decrease is quartic. The signed masses of P give first moment 1, second moment 1, third moment 0, hence κ₂=0 and κ₃=−1. These supply the same derivative and annulus conditions with μ=m. All required conditions now follow, using the polynomial derivative directly off the neighborhood.

## Small exact arithmetic diagnostic

For p=1/4 and t=n/4 the following uses exact integer coefficients for (3+z)^n(3−z)^t. Only the displayed quotient uses floating point; no numerical check is needed for the proof.
```js
function exact(n){const t=n/4;let a=[1n];for(let j=0;j<n+t;j++){let b=Array(a.length+1).fill(0n), sign=j<n?1n:-1n;for(let k=0;k<a.length;k++){b[k]+=3n*a[k];b[k+1]+=sign*a[k];}a=b;}
const signed=a.reduce((u,v)=>u+v,0n), mass=a.reduce((u,v)=>u+(v<0n?-v:v),0n);
if(signed!==1n<<BigInt(2*n+t))throw Error("floor");
function approx(x){const b=x.toString(2).length;return [Number(x>>BigInt(Math.max(0,b-52))),Math.max(0,b-52)];}
const [u,A]=approx(mass),[v,B]=approx(signed);
return [n,u/v*2**(A-B),u/v*2**(A-B)*n**(-1/8)];}

console.log([40,80,160,320,640,1280].map(exact));
```

## All unguarded tile lengths at their critical bias

Combine the mechanism above with [Parmenides' exact phase-zero cutoff](https://github.com/eliottcassidy2000/abstract-structures/commit/a07cbc05eb2b65eb1de1e90fc23ad75b7baa97ef). For any fixed tile length a≥2, let p be the unique solution of 2p^(a−1)(p+a(1−p))=1. Then, for m repeated full a-tiles with no spare marks,
```
R_m = Θ_a(m^(1/8) (1−2p^a)^m).
```
Parmenides' criterion gives a unique global peak at zero. To verify the local orders without differentiating a complex modulus, reverse the cell count, writing Y for the count of zeros in one tile. Put u=a q, α=1/(1−2p^a) and β=α−1. Its normalized signed law is α times Bin(a,q) minus β times the atom at zero. At the threshold β=p/u. In particular μ=αu=u+p, and the variance is α(up−βu²)=0. Using the ordinary binomial cumulants up, up(p−q), up(1−6pq) of orders two through four, direct expansion gives
```
κ₃ = α u p (u−q) = α u p (a−1)q > 0,
κ₄ = α u p (q²−u²) = −α u p (a²−1)q² < 0.
```
For example, when computing κ₄ the variance-zero relation reduces it to E[Y⁴]−4μE[Y³]+3μ⁴, with signed moments. Thus the log modulus first decreases at order four and the centered phase starts at order three. The annulus proof above applies unchanged. At a=3 this is exactly the fair case, while a=2 has critical bias 1−1/√2. This extension is still an offline shell-pairing rate.

## Critical spare ratio: the same sharp power for guarded tiles

In the full a-tile model with a≥2 and any fixed p∈(0,1), put s=2p^a≠1, D=s(1+aq/p)−1. Whenever D≥0 set g=aD/(1−s)², the positive-side threshold of the [exact guard criterion](https://github.com/eliottcassidy2000/abstract-structures/commit/a07cbc05eb2b65eb1de1e90fc23ad75b7baa97ef). For h unused marks with |h−gm|=O(√m), including the case g=0,D=0,
```
R(m,h) = Θ(m^(1/8) |1−2p^a|^m).
```
This covers fair pair tiles with about four spares per tile, as well as fair triple tiles with no spares. The case D<0,g=0 has strictly quadratic damping and is not this transition.

To check the cubic order, reverse the word as above, put u=aq, α=1/(1−s), β=s/(1−s) and d=p−q. The normalized reversed tile is the signed measure α Bin(a,q)−β δ₀; the reversed spare is Bernoulli(q). The threshold identity is g pq=α u(βu−p). The tile's third cumulant is α[u p d−3βu²p+β(1+2β)u³] by the binomial moments; adding g spare cumulants gives
```
κ₃, per tile at critical ratio = αβ u² [(1+2β)u − (2p+q)].
```
If s<1 then βu≥p by g≥0, and the bracket is at least (a−1)q>0. If s>1 then β<−1, so the bracket is negative. In both cases the cubic is nonzero. Variance is zero by the threshold identity. For g>0, the upper bound (1+g x)(1−x)^g in the guard criterion, with x=2pq(1−cos θ), has logarithm −g(g+1)x²/2+O(x³). Hence the first modulus decay is exactly quartic: the upper bound forces a strictly negative fourth log coefficient and the variance already vanishes. For g=0 use the explicit fourth cumulant in the previous section. The strict global peak is inherited from the guard criterion. An O(√m) shift of h adds only an O(√m θ²) term to log modulus and changes cumulants by O(√m), just as in the guarded-XOR proof. This verifies all conditions of the same annulus argument.
