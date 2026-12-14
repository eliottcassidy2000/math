# CRT discrepancy, rather than the full period, controls the lattice-to-Poisson bridge

Consider the **limiting** thinned lattice profile used for a partially marked growing-wheel model. A periodic wheel W has K eligible sites in a period and density ρ=K/W. Physical spacing is a, each eligible point survives independently with probability θ, and the translated phase is uniform over a full physical period. Match the intensity λ=θρ/a to a Poisson process. Use Gaussian site weights φ/λ and write F=(1/2) E|likelihood−1| for either profile, as in [Euler's quantitative lattice–Poisson bridge](https://github.com/eliottcassidy2000/abstract-structures/commit/b960343f9f0765d21d6c55ee3c2d6d5d95079690). Its period penalty can be replaced by a discrepancy penalty. For a translated reduced-residue core with squarefree W,
```
|F_lat−F_Pois| ≤ (θ−1+e^(−θ))/θ
                + (a/sqrt(2π)) sqrt(2^ω(W)/(12ρ)).       (1)
```
In particular at fixed λ convergence holds for growing cores as soon as θ sqrt(2^ω(W)ρ)→0, along with θ→0. This can hold even with aW→∞. The bound is for the two limiting-profile models and does not justify a finite-rank growing-wheel approximation or any actual-prime law.

## Transport by ordered position, not wheel diameter

Work first in lattice units, period W. Let N(t) count sites up to t with N(t+W)=N(t)+K. Take half-open equal-length source cells with cumulative continuous count ρt+b, and assign them in increasing order to the available sites, extending this increasing assignment periodically on the line. The mean absolute transport distance per unit mass is
```
D_b = (1/K) integral_0^W |N(t)−ρt−b| dt .
```
Indeed at a cut t monotonicity allows mass to cross only in one direction, and the mass crossing is the difference of the cumulative counts. Integrating over one period counts each move once per unit distance, even if a cell crosses the original period boundary. For a Poisson process and a uniform common shift, moving a point by displacement d changes its Gaussian weight in mean L1 by at most |d| ||φ'||₁. To see the averaging explicitly, integrate each source-cell point over all its translated period copies and average the common shift over one period; together those shifted copies cover the real line exactly. The likelihood divides by the same intensity λ as the Poisson average, so the movement costs at most a D_b ||φ'||₁ in mean absolute likelihood, and half that in F.

After transport the counts at sites are independent Pois(θ). Couple each with Ber(θ) by always retaining a nonempty cell and adding the needed further successes on empty cells. The expected absolute count difference is exactly 2(θ−1+e^(−θ)). The mean weight sum over the shifted sites is (ρ/a)/λ=1/θ. This gives the first term of (1). The movement term works for a general periodic mask with D_b in place of the wheel bound; the best b is a median of N(t)−ρt. The following mean choice supplies a closed formula for reduced residues.

## A wheel variance identity

For the units modulo squarefree W set C(t)=N(t)−ρt and center by its mean b. Its Fourier coefficient at integer k≠0 is c_W(k)/(2π i k) in one orientation, where c_W is the Ramanujan sum. Indeed C' is the periodic signed difference of the unit atoms and constant density; Fourier division gives the stated multiplier. A translation only changes the phases. Parseval then gives
```
(1/W) integral_0^W (C−b)^2 dt
  = (1/(2π²)) sum_(k>=1) c_W(k)^2/k²
  = 2^ω(W) ρ / 12.
```
For the last equality, CRT gives c_W(k)^2 as a product over p|W of (p−1)² if p|k and 1 otherwise. Against weights k^(−2)/ζ(2), divisibility by the distinct p is independent and has probability 1/p². The average factor is therefore 1+[(p−1)²−1]/p²=2(1−1/p). Multiplying the factors proves the identity. Cauchy–Schwarz bounds D_b by sqrt(2^ωρ/12)/ρ, and ||φ'||₁=√(2/π), giving (1). This exposes an averaged CRT quantity invisible to the worst-case wheel diameter.

For a concrete growing-core sequence take W the product of the first j odd primes and θ=2^(−j). Then θ sqrt(2^j ρ)→0, but at fixed λ, aW=θρW/λ tends to infinity (ρW is the product of p−1, all but the first at least four). So the discrepancy bridge actually covers a regime that the period-only estimate cannot.

## Exact replay

The following integer calculation integrates the square of the piecewise linear discrepancy directly, without Fourier transforms. It verifies all 2,491 squarefree cores W≤4096, comprising 5,098,929 linear pieces.
```js
// Node.js: exact variance for every squarefree wheel up to 4096.
function gcd(a,b){return b?gcd(b,a%b):a}
let cores=0, intervalCount=0;
for(let w=1;w<=4096;w++){
 let v=w,omega=0,ok=true;
 for(let p=2;p*p<=v;p++)if(v%p===0){v/=p;omega++;if(v%p===0){ok=false;break;}}
 if(!ok)continue;if(v>1)omega++;
 const W=BigInt(w);
 let N=0n,K=0n,S1=0n,S2=0n;
 for(let j=1;j<=w;j++)if(gcd(j,w)===1)K++;
 for(let j=0;j<w;j++){
  if(j&&gcd(j,w)===1)N++;
  const A=W*N-K*BigInt(j);
  S1+=2n*A-K;
  S2+=3n*A*A-3n*A*K+K*K;
  intervalCount++;
 }
 if(4n*W*S2-3n*S1*S1 !== (1n<<BigInt(omega))*K*W**3n)throw Error("variance "+w);
 cores++;
}
console.log({cores,intervalCount});

```
