# Sharp prime budget for cost-independent signed bridge forcing in the Catalan chart

The [unbounded-class construction](https://github.com/eliottcassidy2000/math/commit/505018f138002b0c2d1bcd2c8e6365ca6c202173) uses h² primes for h bridges with exact tight cores, one odd anchor pinned at zero, and the single normalized mass equation d·τ=W mod Q. This proves h² is **necessary** for that construction's stronger property: all mass-feasible assignments in the tight-core chart have h distinct nonzero residues up to sign. Equivalently it is necessary to force h classes in every optimum uniformly over all positive loss tables, with the tight-core chart already imposed. It does not lower-bound the prime budget for optimizing just the actual physical Catalan table on arbitrary shores.

## One prime pays for at most one forbidden equality

Let Q be any odd modulus, not necessarily squarefree, and assume d·τ=W mod Q is satisfiable. The h² projective forms to avoid are e_i and e_i±e_j for i<j; an equality f·τ=0 is bad. Fix a prime power p^a exactly dividing Q. If W=0 mod p^a, τ=0 meets both equations at this factor and it cannot block any f. Otherwise write w=v_p(W)<a. A coordinate of f is a unit ±1, so imposing f·τ=0 eliminates one variable by an integral substitution. The remaining single equation is locally solvable iff at least one of its coefficients has valuation ≤w: the image ideal in Z/p^a consists of multiples of p raised to the minimum coefficient valuation (capped at a).

Equivalently the equality is locally impossible iff the reduction of d modulo p^(w+1) is a nonzero multiple of f. Indeed, all substituted coefficients vanish modulo that power exactly when d lies in the cyclic span of f there. The multiple is nonzero by solvability of the original mass equation. A nonzero multiple has the exact support of f because its nonzero entries are units times that multiple. Distinct supports cannot share one nonzero row; on the same two-coordinate support the plus and minus spans intersect only at zero since 2 is invertible. Thus each distinct prime can forbid at most one equality, even if its exponent is huge and W is not a unit.

If no prime blocks a given f, solve both equations locally at every prime power, and combine by CRT. Thus Q needs at least h² distinct active odd primes. The cited construction reaches this bound with W=1. Replacing many prime factors by powers of one prime cannot achieve the same universal separation.

For the cost-independent optimum claim, include the unit table ℓ(0)=0, ℓ(s)=1 if s≠0, which is positive off zero and subadditive. If any assignment has a zero bridge, this table has an optimum with at most h−1 nonzero bridges. If none does, every feasible assignment ties at loss h; any coincident signed class then violates the forcing claim. Conversely, universal separation holds independently of the chosen loss table. This argument does not turn the unit table into the actual physical table.

## Several mass reads, squarefree modulus

If a prime instead has a consistent affine system of rank r_p, with row span V_p, it blocks f only when f belongs to V_p and its constant affine value there is nonzero. If f does not belong to the span, it varies along the kernel, so attaining zero is possible. Pick r_p coordinates onto which restriction of V_p is injective (pivot columns of a row basis). Each nonzero sparse form in V_p projects to a nonzero form on at most two of those coordinates, still with entries ±1 before projective normalization. Projective classes cannot coalesce under the injective map. Hence at most r_p² of the signed equalities can be blocked by that prime, and a necessary multiread bound is sum_p r_p²≥h². The single-prime cap r² is attainable for p>2r by pinning r pivot bridge labels to distinct nonzero values up to sign, with all other labels free. These are statements about retained signed mass reads, not an assertion that independent reads exist in the unmarked chart.

Archive connection: the [rational-jump CRT ledger](https://github.com/eliottcassidy2000/math/blob/513476517759604b92c55e085b2b98a50a6466cb/01-canon/theorems/THM-2520-rational-jump-crt-dichotomy-and-delayed-owner-forcing.md) keeps prime-layer contradictions separate. Here the projection of two-coordinate forms onto a pivot set shows exactly what one prime can charge. No conclusion about either unrestricted [Erdős #600 limit](https://www.erdosproblems.com/600) follows.

## Local replay

This tests the prime-power obstruction against exhaustive solutions for two bridges at odd prime powers through 27, including nonunit mass.

```js
const mod=(x,q)=>(x%q+q)%q;
for(const [p,Q] of [[3,3],[5,5],[3,9],[3,27],[5,25]]){
 const F=[[1,0],[0,1],[1,1],[1,-1]];
 for(let u=0;u<Q;u++)for(let v=0;v<Q;v++){
  const reachable=new Set();
  const equal=F.map(()=>new Set());
  for(let x=0;x<Q;x++)for(let y=0;y<Q;y++){
   const W=mod(u*x+v*y,Q); reachable.add(W);
   F.forEach(([a,b],i)=>{if(mod(a*x+b*y,Q)===0)equal[i].add(W)});
  }
  for(const W of reachable){
   let t=p;while(t<Q && W%t===0)t*=p;
   let count=0;
   F.forEach(([a,b],i)=>{
    const predicted=W!==0 && (u%t!==0||v%t!==0) &&
        Array.from({length:t},(_,z)=>z).some(z=>mod(z*a-u,t)===0&&mod(z*b-v,t)===0);
    if(predicted===equal[i].has(W))throw Error([p,Q,u,v,W,i]);
    count+=+predicted;
   });
   if(count>1)throw Error([p,Q,u,v,W]);
  }
 }
}
```
