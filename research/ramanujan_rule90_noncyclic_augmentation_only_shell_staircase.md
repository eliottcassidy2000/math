# Augmentation-only false lifts on noncyclic clocks

The [cyclic sharpness result](https://github.com/eliottcassidy2000/math/blob/65ad354c400395bc34c236e74aea0bf65a7a7ed0/research/ramanujan_rule90_sharp_augmentation_only_clock_precision.md) deals with integral operators satisfying the Frobenius equation exactly at every nontrivial character. On an elementary abelian clock (C_p)^n the exact precision ceiling for this mechanism is **n(p−1)**. More generally the existence and precision of constant-by-order examples are decided by the whole image-size staircase of the clock, not just its order and exponent.

## A sharp upper bound for elementary clocks

Write |G|=p^n and exp(G)=D=p^s. For an integral U whose only error is augmentation, character values satisfy y_(χ^p)=y_χ^p. Thus if v is the valuation of the top character values, the augmentation has valuation Dv, and every character of order p^k has valuation p^(s−k)v. Assume the seed is nonzero and has zero augmentation, so v is finite and positive.

Fourier inversion groups coefficients by Galois orbits. In the primitive p^k field the trace of any integer is divisible by p^(k−1): use the integer power basis of ζ and its Ramanujan sums. Consequently any contribution to a coefficient before division by p^n from conductor p^k has valuation at least floor(p^(s−k)v)+k−1, and the trivial contribution has valuation Dv. If v≥n−s+2, all these valuations are at least n+1 (use p^j−1≥j). This would make the entire seed zero. The radical calculation applies to a top character exactly as on the cyclic clock: its D-th power is the rational augmentation. Therefore v is integral for odd p and for s≤2 in the binary case, and half-integral in the other binary cases. This yields bounds D(n−s+1)−n and D(n−s+3/2)−n respectively on the passing exponent, which is always Dv−n because the sole residual projector is \(p^{-n}\sum_{g∈G}g\).

On (C_p)^n take E₀=p^(−n)Σg and U=p^n(1−E₀)+p^(pn)E₀. Its nontrivial character values are p^n, the augmentation is p^(pn), and every nontrivial character maps to the trivial one under pth power. The seed is minus the sum of all group elements, nonzero with zero augmentation. It passes exactly pn−n digits, matching the general upper bound in s=1. For p=2 this is below the [actual full-test elementary optimum](https://github.com/eliottcassidy2000/math/blob/936b0734d1b037c3638b8d9b80e55d0313016e48/research/hardy_rule90_elementary_binary_clock_sharp_zero_stop_20261214.md) once n≥4; those better examples necessarily leave some error off the augmentation.

## Exact image staircase test for constant rational conductors

Put a_j=log_p |p^j G| for 0≤j<s, and E_j the normalized sum on p^j G. Its evaluation is one precisely on characters of order dividing p^j. If every order-p^k shell has one rational value, write z for the top one. Every other shell must have z_k=z^(p^(s−k)), and
`U=z_s+Σ_(0≤j<s)(z_j−z_(j+1))E_j`.
For integer b=v_p(z)>0, the jth increment on its subgroup has valuation b·p^(s−1−j)−a_j. These subgroup supports are strictly nested and terminate above the identity. On the successive differences of the subgroups, coefficients recover the partial sums of the increments; subtracting successive partial sums recovers each scalar increment. Thus integrality is equivalent to all those valuations being nonnegative, and survival of a nonzero seed is equivalent to equality in at least one. It follows that this class has such a seed **if and only if**
`R=max_(0≤j<s) a_j/p^(s−1−j)`
is an integer, in which case necessarily b=R and precision is exactly DR−n. Choosing z=p^R realizes it. This is a full characterization for constant rational values on shells, not for arbitrary phase variation along distinct cyclic subgroups. For example C₄×C₄ has R=2 and gets four passing digits, whereas C₄×C₂ has R=3/2 and has no such nonzero seed in this class. This does not exclude other mechanisms there.

The replay checks seven image profiles by literal group convolution. Neither this finite test nor the [separate common rational phase forest](https://github.com/eliottcassidy2000/math/blob/9620011f09cc2597912709d09fa9ab8b4c086c8a/research/rule90_common_rational_abelian_frobenius_phase_forest_denominators_20261214.md) constructs an absolute shtuka.

```js

const v=(x,p)=>{if(x===0n)return Infinity;let k=0;while(x%p===0n){k++;x/=p;}return k;};
for(const [p0,E] of [[2,[1,1,1]],[3,[1,1,1]],[2,[2,2]],[2,[2,1]],[3,[2,1]],[2,[3,1,1]],[2,[2,1,1]]]){
 let p=BigInt(p0),D=E.map(z=>p0**z),s=Math.max(...E),n=E.reduce((a,b)=>a+b,0),N=p0**n;
 let G=Array.from({length:N},(_,k)=>D.map(m=>{let x=k%m;k=Math.floor(k/m);return x;}));
 const id=a=>{let x=0;for(let j=D.length-1;j>=0;j--)x=x*D[j]+a[j];return x;};
 const t=Array.from({length:s},(_,j)=>E.reduce((u,e)=>u+Math.max(0,e-j),0));
 let rho=Math.max(...t.map((a,j)=>a/p0**(s-1-j))),b=Math.ceil(rho),w=Array.from({length:s+1},(_,j)=>p**BigInt(b*p0**(s-j)));
 let U=G.map(g=>w[s]*BigInt(g.every(x=>x===0))+t.reduce((v,a,j)=>v+(g.every((x,i)=>x%(p0**Math.min(j,E[i]))===0)?(w[j]-w[j+1])/p**BigInt(a):0n),0n));
 if(U.some(x=>x%p!==0n)!==(b===rho))throw Error("seed");
 let f=Array(N).fill(0n);f[0]=1n;
 for(let t=0;t<p0;t++){
  let g=Array(N).fill(0n);
  for(let i=0;i<N;i++)for(let j=0;j<N;j++)g[id(G[i].map((x,k)=>(x+G[j][k])%D[k]))]+=f[i]*U[j];
  f=g;
 }
 for(let i=0;i<N;i++)f[id(G[i].map((x,k)=>p0*x%D[k]))]-=U[i];
 if(f.some(x=>v(x,p)!==b*p0**s-n))throw Error("precision");
 console.log({p:p0,E,rho,b,seed:b===rho,precision:b*p0**s-n});
}
```
