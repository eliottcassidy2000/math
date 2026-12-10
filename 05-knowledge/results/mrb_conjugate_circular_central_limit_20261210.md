# Full circular central limit theorem for conjugates of finite MRB sums

Let S_N=Σ_(n≤N)(−1)^n(n^(1/n)−1). Choose a conjugate uniformly, subtract its mean, and divide by √N. **The resulting law converges to the standard circular complex Gaussian**, with density π^(-1)exp(−|z|²); the real and imaginary parts in the limit are independent N(0,1/2).

This extends the [large-prime Gaussian factor](mrb_large_prime_gaussian_conjugate_factor_20261210.md) from variance log 2 to the whole normalized variance. The new input is a conditional fourth-moment bound valid even when a largest-prime block contains more than √N terms. It concerns finite conjugates, not the arithmetic nature of the positive-real limit.

## 1. Blocks in an order they can be revealed

By the [exact field and degree theorem](mrb_exact_partial_sum_degree_20261210.md), a uniform conjugate is evaluated by a uniform character on the finite exponent group, and each embedding occurs exactly once. Its rational-prime coordinates, further split by primary denominator prime, are independent. The phase of n^(1/n) is the character on the vector with r-coordinate v_r(n)/n. In particular all different radical vectors are pairwise orthogonal; the only duplicate is n=2,4, and n=1 is deterministic.

Set Q=exp(log N / sqrt(log log N)) and keep n with largest prime q>Q and q²∤n. For such terms n=qk, with k≤N/q, q∤k, and every prime of k less than q. Reveal primary denominator coordinates in increasing prime order, and denote the normalized contribution of the q block by X_q. It is measurable after revealing q, and its dependence on the new q-primary characters has frequency vector

    γ_q(k) = (k^(-1)·v_r(qk) mod q)_r.

This follows by projecting 1/(qk) to its q-primary part, which equals k^(-1)/q mod 1. The field may contain other primary directions at q; character evaluation on this particular subgroup still averages to zero unless the vector is zero.

The rational-prime **q coordinate** of γ_q(k) is k^(-1), so every conditional mean vanishes. If γ_q(k)=γ_q(l), the q coordinate fixes their common scalar; the other coordinates then show all valuations match mod q. Since all valuations are ≤log₂N<q for large N, they match as integers and k=l. Similarly γ_q(k)+γ_q(l)=0 would first force opposite scalars and then matching valuations, hence k=l and 2k^(-1)=0, impossible. Thus each conditional real covariance is (V_q/2) times the identity, where the deterministic variance V_q is (1/N) times Σ_(eligible k)(qk)^(2/(qk)).

## 2. A fourth moment counts only powerful products

In E(|X_q|⁴ | earlier coordinates), a term can survive only for a relation

    γ_q(k₁)+γ_q(k₂)=γ_q(k₃)+γ_q(k₄).

If a rational prime r divides exactly one of the k_i, its r-coordinate cannot vanish: the single nonzero contribution is ±k_i^(-1)v_r(k_i) with 0<v_r(k_i)<q. Every prime dividing the product k₁k₂k₃k₄ must therefore occur in at least two factors. In particular the product is *powerful*, meaning that no prime has exponent one. This is a necessary support condition, not a claim that every powerful product contributes.

Put K=floor(N/q). Every powerful integer ≤K⁴ has a representation a²b³ with b squarefree: use b once exactly where a prime exponent is odd. Therefore there are at most K²Σ_(b≥1)b^(-3/2)=O(K²) eligible products. For any product m≤N⁴ the number of ordered four-factor decompositions is τ₄(m)≤exp(O(log N/log log N)). For an elementary uniform check of the latter bound, split its prime powers p^e at p=√log N. At the small primes, each factor binom(e+3,3) has logarithm O(log log N), and there are at most √log N primes. At larger primes, bound binom(e+3,3)≤4^e and Σe≤4log N/log(√log N). The support count thus gives, uniformly in all earlier phases,

    E(|X_q|⁴ | earlier coordinates)
      ≪ N^(−2) K² exp(O(log N/log log N)),

since each unnormalized summand has modulus at most two. Summing over q>Q gives a bound O(exp(O(log N/log log N))/Q)=o(1). This is exactly where charging each private prime to actual support, rather than bounding by the worst block length, matters.

## 3. Almost all the variance remains, and the conditional errors telescope

The excluded terms with a squared prime factor q>Q are at most NΣ_(j>Q) j^(−2)=O(N/Q). For the Q-smooth terms n≥√N use

    (log N)/2 ≤ Σ_(p≤Q) Σ_(j≥1) log p · 1_(p^j|n).

Summing over these n and then relaxing to all integers ≤N shows their count is at most (2N/log N)Σ_(p≤Q) log p/(p−1) = O(N log Q/log N). The last bound follows by partial summation from the elementary Chebyshev estimate Σ_(p≤x)log p=O(x); the difference between 1/(p−1) and 1/p contributes a convergent sum. With n<√N included the omitted count is o(N). By exact global orthogonality, the centered omitted contribution has second moment o(1) after normalization. The retained total variance ΣV_q→1, since n^(2/n)→1 uniformly for n>Q.

For fixed h∈R², conditional Taylor expansion gives

    E(exp(i⟨h,X_q⟩) | earlier coordinates)
       = 1 − |h|²V_q/4 + O_h(E(|X_q|³ | earlier coordinates)).

The sum of uniform remainder bounds tends to zero: use Cauchy–Schwarz first in conditional expectation and then over q, pairing ΣV_q=O(1) with the uniformly vanishing sum of fourth bounds. Also ΣV_q²→0 by the same fourth bound. The product of deterministic factors therefore tends to exp(−|h|²/4). To replace the conditional factors by this product, condition first at the **last** revealed block: each prefix phase has modulus one, and the deterministic replacement factors have absolute value at most one for large N. Repeating the replacement from last to first costs at most the sum of the uniform errors. This does not assume that the blocks themselves are unconditionally independent. The omitted second moment then shows the same limit characteristic function for the full normalized conjugate. This proves the theorem.

For example the log 2 Gaussian disk bound in the previous note improves to a limiting maximal disk mass of 1−exp(−r²) at every radius r≥0: take the disk centered at zero for the matching lower bound, and use tightness and convergent centers for the upper bound. The result does not decide whether the particular real MRB limit is rational.

## Finite support replay and archive controls

This explicitly compares all ordered frequency pairs in sample largest-prime blocks, keeping the full q-primary vector. For every pair collision, it checks the necessary powerful-product test before counting it.

~~~js
const prime=n=>n>1&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(n))-1)},(_,i)=>i+2).every(d=>n%d);
const val=(n,p)=>{let j=0;while(n%p===0){n/=p;j++;}return j;};
let energy=0;
for(const [q,K] of [[5,50],[7,80],[11,130],[17,240],[23,350]]) {
  const ps=Array.from({length:q-2},(_,i)=>i+2).filter(prime);
  const mod=n=>(n%q+q)%q;
  const ks=[];
  for(let k=1;k<=K;k++)if(k%q){
    const vals=ps.map(p=>val(k,p));
    if(vals.some(x=>x>=q))continue;
    if(ps.reduce((z,p,i)=>z*p**vals[i],1)===k)ks.push({k,vals,inv:Array.from({length:q-1},(_,i)=>i+1).find(z=>z*k%q===1)});
  }
  const freq=ks.map(({inv,vals})=>[inv,...vals.map(e=>mod(inv*e))]);
  if(new Set(freq.map(String)).size!==ks.length)throw Error("frequency collision");
  const buckets=new Map();
  for(let i=0;i<ks.length;i++)for(let j=0;j<ks.length;j++){
    const key=String(freq[i].map((v,k)=>mod(v+freq[j][k])));
    const b=buckets.get(key)??[]; b.push([i,j]); buckets.set(key,b);
  }
  for(const b of buckets.values())for(const [i,j] of b)for(const [k,l] of b){
    for(let s=0;s<ps.length;s++){
      const e=ks[i].vals[s]+ks[j].vals[s]+ks[k].vals[s]+ks[l].vals[s];
      if(e===1)throw Error("nonpowerful product");
    }
    energy++;
  }
}
console.log(energy, "matching ordered frequency pairs checked");
~~~

- [June eight-node Toeplitz coverage](https://github.com/eliottcassidy2000/math/commit/0f36830bec1eab79d4ca20e49fa9cc50b06b8806) separates exact Gram controls from rearrangement bounds. Here the conditional Gram test is exact, but a separate fourth-moment argument is required to make large blocks negligible.
- [Affine-variable Jacobian descent](https://github.com/eliottcassidy2000/math/commit/67ac95d306a03baa06208f91e03ccef7976c4612) preserves the individual zero positions during projection. Here each prime occurring in exactly one factor leaves a nonzero coordinate and cannot be averaged away.
- [March falling-factorial tournament counts](https://github.com/eliottcassidy2000/math/commit/fe6af725553867e04feaa5405223b201c01683fd) require separating actual distinct support from ordered witnesses. Here first count the powerful products, then count at most τ₄ ordered witnesses to each one.
