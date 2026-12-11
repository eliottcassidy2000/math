# The discarded Erdős #50 tail has a sharp prefactor and a shell bridge

**Independent Bernoulli-prime model, not a result about interval-prime Kummer marks.** Let X_Y=Y Σ_(p>Y) I_p log(p/(p−1)), with independent I_p of mean 1/p, and K(s)=log E exp(s X_Y). As in [Hadamard's endpoint profile](https://github.com/eliottcassidy2000/math/commit/51b29fca255a00c6e735780f60226239883ef627), take H→∞, H≤Y^(1−δ) for fixed δ>0, with H/[log(H log Y)]²→∞. Let s be the exact tilt with K′(s)=H. Then
```
     P[X_Y≥H] ~ exp(K(s)−sH)/(s sqrt(2π K″(s))).
```
The overshoot s(X_Y−H) under this event converges to a mean-one exponential.

There is also a joint fluctuation result refining the mean endpoint profile. For disjoint bounded intervals I_j in the endpoint address v_p=s(p/Y−1), let N_j count marked primes in I_j and let u_j=∫_(I_j) exp(−v)dv. Center each count at its **exact** tilted mean. Then under the hard event, (N_j−E_sN_j)/sqrt(H) converges to a centered Gaussian vector of covariance
```
                 diag(u) − u uᵀ .
```
The Gaussian vector and the microscopic overshoot are asymptotically independent. The correction couples bands that were independent under the tilt. This includes the sharp-cutoff scale of [the head-tail saddle](hardy_erdos50_sharp_unconditional_head_tail_cutoff_20261211.md); it does not strengthen the finite-head derivative criterion below that scale.

## Resolve the nearly integer jump aliases one by one

Write b_p=Y log(p/(p−1)) and W=s(X_Y−H). Hadamard's endpoint estimates give s=log(H log Y)+log log(H log Y)+o(1), K″(s)∼H, tilted occupancies r_p≪1 uniformly, and for fixed compact v-intervals the occupancy-weighted measure divided by H tends to exp(−v)dv. On such intervals sb_p=s−v_p+o(1), and `r_p≈exp(s−v_p)/Y` is comparable across a bounded band.

For any fixed compact frequency bound M, the centered characteristic function of W has, with c_M>0, the bound
```
 |φ_s(ξ)| ≤ exp(−c_M H[dist(sξ,2πZ)² + ξ²]),   |ξ|≤M.
```
Indeed every Bernoulli factor pays exp(−c r_p dist(sb_p ξ,2πZ)²). Choose two thin endpoint subbands separated by a fixed nonzero gap, small enough that across them the sb_p differences are in [d,D] with MD<π. Pair a positive fraction of their primes (their counts are comparable by the quantitative prime number theorem used in the endpoint proof). For a pair, at least one distance, in squared sum, pays a constant times ξ², since the phase difference has no wrap. The pair weights sum to ≳H. That gives the ξ² term. On a bounded subband, dist(sξ)≤dist(sb_p ξ)+C|ξ|, so using a sufficiently small fraction of this bound together with the two-band bound also pays the first term. If one also inserts fixed frequency θ for the band-count fluctuations, the prime phases change by O_θ(H^−1/2) in the inspected bands. The same bound holds up to a fixed multiplicative exp(O_θ(1)), using (x−y)²≥x²/2−y² and the O(H) total band weight.

Divide the compact frequency region into cells centered at 2πj/s. For j≠0 the envelope integral over a cell is O((s√H)^−1 exp(−c′Hj²/s²)), since |ξ|≥π|j|/s there and the first term is Gaussian around the cell center. The sum over all nonzero j is o(1/(s√H)) as H/s²→∞. **Keeping these Gaussian cell widths matters:** a single uniform annulus bound would need an artificial extra log margin. The central cell is controlled on scale 1/(s√H), with an integrable Gaussian domination after rescaling.

## Mixed local limit and untilting

Under the exact tilt, the vector consisting of (X_Y−H)/√H and the band counts divided by √H after exact centering converges to normal with covariance
```
                   [ 1       uᵀ      ]
                   [ u     diag(u)  ].
```
This follows directly from the independent Bernoulli triangular array, bounded summands, the endpoint mass calculation, and K″∼H. For a linear combination of those variables the total unnormalized absolute third moments are O(H) (use b_p≤1+o(1), the variance bound for X_Y, and O(H) expected band counts). That gives the Lyapunov bound after √H scaling. Fourier inversion in W and the cell estimates, with θ fixed for the count fluctuations, then give the limiting integral equal to 1/√(2π) times the Fourier transform of the Gaussian conditioned on the first normal coordinate zero. Its covariance is diag(u)−u uᵀ.

More explicitly, multiplying tilted measures by s√H, the normal coordinate is locally Lebesgue and the band limit is the stated Gaussian. A translated squared-sinc majorant bounds every unit interval in W by O((s√H)^−1), using the same alias sum at θ=0. Extend smooth compact-frequency tests by this bound, remove the zero-boundary using the local limit, and insert exp(−W)1_(W≥0). Exponential decay plus the uniform interval bound makes truncation harmless. The resulting weighted finite measures, after normalization, converge in characteristic functions to Exp(1) times the conditional Gaussian. This gives joint independence and the prefactor, replacing H by K″(s)∼H. The strict vs non-strict boundary gives the same limit since its scaled local mass tends to zero.

The following small quadrature checks the alias-cell Gaussian envelope (not the exact finite prime characteristic function). The proof above, including the difference-of-addresses argument, is what licenses summing the aliases.

```js
const rows=[];
for(const [s,H] of [[10,500],[10,1500],[20,10000],[50,100000],[80,1000000]]){
 const dt=.025,n=Math.ceil(20/dt),terms=[];
 for(let j=0;j<5;j++){
  let a=0;
  for(let k=0;k<n;k++){
   const u=-10+(k+.5)*dt,xi=(2*Math.PI*j+u/Math.sqrt(H))/s;
   a+=Math.exp(-u*u/2-H*xi*xi/16)*dt;
  }terms.push(a);
 }
 if(terms.some((x,i)=>i&&x>terms[i-1]))throw Error("alias bound ordering");
 rows.push({s,H,ratio:H/(s*s),first:terms[1]/terms[0],second:terms[2]/terms[0]});
}
console.log(rows);
```
