# A fixed Gilbreath row has a uniform large-modulus density bound on actual primes

Fix depth d≥1 and ε>0. Row zero is the consecutive odd-prime half-gap row, and row d uses d+1 consecutive half-gaps. Let X≤x≤2X and X^ε≤H≤X; use only entries whose entire prime window lies in (x,x+H]. Then the number A_d(m) of entries divisible by a given integer m≥2 satisfies, uniformly in x,H,m and 1≤L≤log X,

    A_d(m) ≪_(d,ε) (H/log X) [ L^(−1) + L^(d+1)/m + L^d/log X ].

Thus, optimizing with L=min(m,log X)^(1/(d+2)) gives

    A_d(m) ≪_(d,ε) (H/log X) · min(m,log X)^(−1/(d+2)).

For **positive** multiples of m the last term disappears, and the resulting estimate holds for all L≥1. Choosing L=m^(1/(d+2)) gives O_(d,ε)((H/log X)·m^(−1/(d+2))) even when m exceeds log X. For literal zero entries, the middle term disappears, yielding A_d(0)≪_(d,ε) (H/log X)·(log X)^(−1/(d+1)). Both are upper bounds for **actual consecutive primes**, not just independently chosen residue lifts. On any band with ≫H/log X primes, fixed-depth rows are therefore sparse in divisibility whenever the tested modulus grows, with a constant uniform over m. This does not show a vanishing fraction for a fixed small prime or give a bound uniform as d grows.

## Truncate by the total gap budget, not a global maximum gap

Set B=ceil(L log X). The number of half-gaps >B among primes of the interval is ≤H/(2B), by summing the gaps. Each belongs to at most d+1 observation cones. Charge these windows to the L^(−1) term. This needs neither a Cramér cap nor a prime distribution assumption inside I.

Fix a complete sign choice for the depth-d absolute-difference formula. Its apex is a linear form ℓ on the d+1 half-gaps g_0,...,g_d, with coefficient sum zero and final coefficient ±1. Indeed the first signed differences annihilate an equal increment of all gaps, and the last input edge has a unique path to the apex. There are only O_d(1) possible forms, even counting tie choices arbitrarily. Replace consecutive prime windows by all prime realizations of these gap patterns for an upper bound.

## Average along the common increment that leaves every fold unchanged

Write g=(u,u+v_1,...,u+v_d), so ℓ(g)=ℓ(0,v_1,...,v_d) is independent of u. Call the v's the shape. There are O_d(B^d/m+B^(d−1)) admissible shapes, since all |v_j|≤B and the coefficient of v_d is ±1. For ℓ=0 the count is O_d(B^(d−1)). For ℓ a strictly positive multiple of m, first fix its value. There are O_d(B/m) possible values and O_d(B^(d−1)) shapes for each. Thus the shape-rounding term vanishes for positive multiples. The progression direction (1,...,1) is exactly the mark left invisible by every fold, but it changes each prime-offset distance.

For any single shape and admissible u, write the prime offsets as 0, 2g_0, 2(g_0+g_1), …, 2(g_0+···+g_d). Put k=d+2. The [Selberg upper-bound sieve, Theorem 30 and the fixed-dimension calculation in Theorem 32](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) give the uniform upper bound for its realizations in I

    ≪_(d,ε) H/(log X)^k · ∏_(i<j) F_d(|offset_j−offset_i|),

where F_d(n)=∏_(p|n)(1+C_d/p) for a sufficiently large constant C_d. Here is the uniformity justification. Ignore primes up to 2k (a fixed change). At larger primes the forbidden count is k except at factors of the product of pairwise differences, where it is at most k. Compare the actual local weights ν_p/(p−ν_p) to baseline k/(p−k) via the nonnegative convolution of the type used for [two-form translation overlap](https://github.com/eliottcassidy2000/math/blob/48a2257e94695f1ddd7a77233cb2e08f33a0c51f/research/weil_gilbreath_actual_prime_tail_sharp_translation_overlap_20261214.md): use squarefree correction weight equal to their difference at each bad prime and zero otherwise. Its Euler product is at most the displayed F_d product. The baseline denominator at cutoff R=H^(1/4) is ≫_d(log R)^k. Remainders in the interval sieve contribute at most Σ_(n≤R²) τ_3(n) k^ω(n)≪_d H^(3/4), smaller than H/(log X)^k. Since all original primes exceed R there are no primes lost at the sifting cutoff.

Each offset difference, as u varies within a shape, is a positive affine function of u with nonzero slope, and takes distinct values in [1,2(d+1)B]. All fixed moments of F_d over this interval have sum O_d(B): expand F_d(n)^j as a divisor sum with squarefree local increment O_(d,j)(1/p), then sum multiples and use ∏_p(1+O_(d,j)(1/p²))<∞. Hölder over the binom(k,2) marked offset pairs now bounds the entire sieve product summed over u by O_d(B), independently of which shape and residue survived. In particular no factor (loglog X)^C is charged for each individual discriminant.

Multiply by the shape count. Before the large-gap charge, the total is

    O_(d,ε)( H/(log X)^(d+2) · (B^(d+1)/m + B^d) ).

Substitute B and sum over sign choices to conclude.

## Scope and finite check

On the dense short windows supplied by [Guth–Maynard, Corollaries 1.3–1.4](https://arxiv.org/html/2405.20552v2), this bounds the fraction of eligible starts, for each fixed d, by the same expression. A divisible run wholly contained in a window cannot be longer than that window's entire count. It does not supply the conjectural small-window bounds or resolve the small fixed odd primes. It is compatible with finite all-divisible polynomial-gap fixtures from the [quadratic obstruction note](https://github.com/eliottcassidy2000/math/blob/ef03868fe743190a1bef092d6906d355269f5065/research/gilbreath_actual_gap_wheel_period_obstruction_and_quadratic_barrier_20261214.md): those are neither long dense prime bands nor a lower density of occurrences.

The archive's other distinction is the [odd signed-path diamond](https://github.com/eliottcassidy2000/math/blob/3c85c859392225695ff402c0935f742cf0e6069b/research/hardy_gilbreath_odd_prime_digit_lift_signed_diamond_interference_20261214.md). Here all physically possible sign rows are retained in a finite union, not replaced by a single unsigned Pascal row. The gap-translation kernel, prime wheel and signed comparison forest meet only after fixing depth.

```js
function profiles(k){
 let S=new Map([["1",[1]]]);
 for(let n=2;n<=k;n++){
   const T=new Map();
   for(const c of S.values())for(let bits=0;bits<2**(n-1);bits++){
      let v=Array(n).fill(0);for(let i=0;i<n-1;i++){const u=c[i]*((bits>>i&1)?1:-1);v[i]-=u;v[i+1]+=u;}
      T.set(v.join(),v);
   } S=T;
 }return [...S.values()];
}
function audit(){
 let n=0,tmax=0;
 for(let k=2;k<=7;k++)for(const f of profiles(k)){
  if(f.reduce((a,b)=>a+b,0)||Math.abs(f.at(-1))!==1)throw Error("bad fold factor");
  const q=(k-2)*k*(k+1)/2;
  for(let t=1;t<=q+1;t++){
   const v=f.slice(0,-1).map((_,i)=>t**i);v.push(-v.reduce((a,b,i)=>a+b*f[i],0)*f.at(-1));
   let good=true;
   for(let i=0;i<k;i++){let x=0;for(let j=i;j<k;j++){x+=v[j];if(x===0)good=false;}}
   if(good){n++;tmax=Math.max(tmax,t);break;}
   if(t===q+1)throw Error("no permitted direction");
  }
 }
 return {n,tmax};
}
function replay(x,H){
 const end=x+H,z=new Uint8Array(end+1),p=[];
 for(let a=2;a*a<=end;a++)if(!z[a])for(let b=a*a;b<=end;b+=a)z[b]=1;
 for(let a=x+1;a<=end;a++)if(!z[a])p.push(a);
 let g=p.slice(1).map((a,i)=>(a-p[i])/2),report=[];
 for(let d=1;d<=5;d++){g=g.slice(1).map((b,i)=>Math.abs(b-g[i]));report.push([d,g.length,...[3,11,31,101,0].map(m=>g.filter(b=>m?b%m===0:b===0).length)]);}
 return report;
}
console.log(audit()); // 9646 symbolic coefficient rows, all using direction (1,...,1).
console.log(replay(1000000,32768));
// columns: depth, eligible cells, divisible by 3, 11, 31, 101, literal zero
```
