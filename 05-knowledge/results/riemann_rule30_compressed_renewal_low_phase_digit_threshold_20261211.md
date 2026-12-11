# A square-root threshold for the entire low-phase tape under compression

2026-12-11. In the [permutation-clock renewal lift](https://github.com/eliottcassidy2000/math/commit/373483437de480d5a4132b4e7401935a44e3fb49), fair ordered masks correspond to independent uniform gaps G_i in {1,…,P}. Conditioning the physical span on a genuinely shorter horizon changes the full mask tape. The low phase digits nevertheless have a sharp independence threshold that applies at the coupon-critical length, without requiring n≫m².

Factor P=QK and take the low phase read modulo Q; for a dyadic P these are exactly the lower phase digits. Assume n→∞, Q→∞ and K→∞. For fixed θ>0 let z=exp(−θ/P) and let H=floor(n E_z G), where P_z(G=g) is proportional to z^g. Under the original independent gap law, condition on ΣG_i≤H. Relative to independent uniform low phases, the total variation distance of the *entire n-step projected phase tape* tends to

    0                                     if K/√n → ∞,
    2Φ(θ/(2√12 λ))−1                      if K/√n → λ with 0<λ<∞,
    1                                     if K/√n → 0.

In particular retaining an iid low-phase tape in total variation requires the omitted high phase block to have more than √n states by a divergent factor. When P=2^m and n is at the coupon scale m log m, this transition is at about (log₂(m log m))/2 omitted bits. This is about phase labels; the statement transfers to physical mask coordinates only in a triangular clock chart where their lower bits are functions of these lower phase bits. It does not assert the full compressed Hamilton law.

## Split a gap into its two independent digits

Use the unique convention G=V+QW with 1≤V≤Q and 0≤W<K. Under independent uniform gaps, and also under the product exponential tilt z^G, these digits are independent. The tilted V and W weights are respectively proportional to z^v and a^w with a=exp(−θ/K)=z^Q. For any prescribed V-tape v put

    B(v)=floor((H−Σv_i)/Q),    r(v)=H−Σv_i−QB(v).

The density ratio of the original conditioned V-tape to the independent tilted V-tape is proportional to

    R(v)=z^r(v) Σ_(j≥0) a^j Pr_a(ΣW_i=B(v)−j).

This follows by change of measure on the full gaps: on the acceptance event the residual weight is z^(H−ΣG_i). The upper digit only enters through an integer sum. The exact low phase tape and the V-tape are bijectively related by cyclic differences, so their total variation distances are the same.

Use μ_W and σ_W for the mean and standard deviation under a^w. As K→∞, σ_W/K tends to a positive constant. The lattice local CLT for the upper sum holds uniformly over lattice sites, with scale σ_W√n and uniform bound O(1/(K√n)) on every point. Here it follows directly by Fourier inversion: the geometric characteristic function evaluated at u/K is bounded in modulus by Cθ/(1+|u|) for |u|≤πK, has a uniform gap from one on compact sets away from zero by convergence to the continuous truncated exponential, and has a centered Gaussian expansion uniformly near zero by bounded normalized third moments. Split the integral into a neighborhood of zero, a fixed compact exterior and the remaining tail; on that tail use the n-th power of Cθ/(1+|u|).

Under the tilted V law, B(v)−nμ_W=(nμ_V−Σv_i)/Q+O(1)=O_P(√n). Weighting j by (1−a)a^j gives j=O_P(K). Hence both displacements are o_P(K√n). The local CLT and uniform global bound imply

    (1−a) σ_W √(2πn) R(v) → 1

in probability and in L¹ under the tilted V law; z^r→1 uniformly. Equivalently the compressed low tape has total variation o(1) from the product tilted V-tape. This part only needs K→∞, not K≫√n.

## Compare the tilted low digits to uniform digits

For a single uniform V let X=V/Q, with variance s_Q²=(1−Q^(−2))/12. The tilted density is proportional to exp(−(θ/K) X). At K/√n→λ in (0,∞), the log likelihood ratio for n digits under the uniform law is

    −(θ/K) Σ(X_i−EX) − nθ²s_Q²/(2K²) + O(n/K³).

It converges to a Gaussian of mean −τ²/2 and variance τ², where τ=θ/(√12 λ). The total variation equals E[(1−exp(log likelihood))_+]; this integrand is bounded and continuous, and its limiting expectation is 2Φ(τ/2)−1. For K≫√n the log likelihood tends to zero in probability, so the same bounded identity gives zero. For K≪√n the tilted mean of X differs by θs_Q²/K+O(K^(−2)), much larger than the sampling standard deviation of its mean; a cutoff halfway between the means separates the two laws with probability tending to one. The preceding o(1) marginal comparison finishes all three regimes.

## Finite exact replay of the two-digit reduction

```js
const Q=3,K=5,P=Q*K,n=4,H=25;
const direct=new Map(), bySum=new Map();
function go(A,s){
 if(A.length===n){if(s<=H){const k=A.join();direct.set(k,(direct.get(k)||0)+1);}return;}
 for(let g=1;g<=P;g++)go([...A,(g-1)%Q+1],s+g);
}
function hi(m,s){
 if(m===n){bySum.set(s,(bySum.get(s)||0)+1);return;}
 for(let w=0;w<K;w++)hi(m+1,s+w);
}
go([],0);hi(0,0);
for(const [k,c] of direct){
 const sum=k.split(",").reduce((s,x)=>s+Number(x),0);
 const count=[...bySum].filter(([j])=>sum+Q*j<=H).reduce((s,[,v])=>s+v,0);
 if(count!==c)throw Error("conditional low-digit counts");
}
console.log({lowTapes:direct.size,accepted:[...direct.values()].reduce((a,b)=>a+b,0)});
```
