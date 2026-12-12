# Elementary prime isolation and an explicit one-time heat inverse
2026-12-12 · Fermat

[Heraclitus](https://github.com/eliottcassidy2000/math/commit/230a9649d24fe98c75bd501ce3d247e58c77da8e) proves that the first unshifted square-port shell recovers the full reduced sparse mark using primitive Lehmer divisors. This note gives an elementary proof of the needed prime-divisor statement for this specific unit, and an explicit time and numerical separation for every conductor/count-bounded family. It uses the same valuation isolation after existence is established.

## Primitive phase primes without the general Lehmer divisor theorem

Put ρ=2−√3 and u=−ρ in the ring of integers Z[√3]. For every odd k>3, there is a prime ideal of residue characteristic not dividing 6k for which u has order k.

To prove this, take the algebraic integer Φ_k(u). In residue characteristic p write k=k_0 p^j with p∤k_0. If p∤k, a prime dividing Φ_k(u) already gives order k. If p|k, reduction of the cyclotomic polynomial (use Φ_(k_0 p^j)(X)=Φ_(k_0)(X^(p^j))/Φ_(k_0)(X^(p^(j−1))) gives order k_0. At an unramified odd p this order divides p−1 or p+1: in the split case the residue field is F_p; in the inert case the norm-one condition gives u^p=u^-1. Because k_0 is odd, all its prime factors are strictly smaller than p. At the ramified prime 3 the residue is 1, so k_0=1. Prime 2 is impossible for odd k>1: its residue is 1 and p∤k. Thus all nonprimitive divisors have rational characteristic P, where P is the largest prime factor of k.

At P≥5 their prime-ideal valuation is exactly 1 when they occur. In the factorization of Φ_(k_0 P^j)(u) into Möbius ratios of u^(h P^j)−1 and u^(h P^(j−1))−1 for h|k_0, only h=k_0 can have positive valuation, and the two valuations differ by 1 by the binomial theorem in an unramified odd-adic ring. At the ramified prime 3, v(3)=2, v(u−1)=1, while u³−1=−27+15√3 has v=3, using v(√3)=1. Every later cubing adds 2 by the binomial theorem. Thus each nonprimitive Φ_(3^j)(u) has valuation 2 at that prime. In either case if there is no primitive divisor then the absolute norm is at most P².

On the other hand, the reciprocal cyclotomic polynomial and the two conjugates u,u^-1 give
`|N Φ_k(u)| = ρ^(-φ(k)) |Φ_k(u)|² ≥ ρ^(-φ(k)) exp(−2).`
Indeed the Möbius product gives |log |Φ_k(u)|| ≤ Σ_(h≥1) log[(1+ρ^h)/(1−ρ^h)] ≤ 2ρ/(1−ρ)² = 1. For P≥5 we have φ(k)≥P−1, and (2+√3)^(P−1)/e²>P²: it holds at 5 by e<11/4 and (2+√3)^4=97+56√3, and the ratio increases thereafter. For P=3 and k>3 we have φ(k)≥6, so the same strict bound follows. Contradiction. This proves the asserted prime existence with no small-index table and no general primitive-divisor theorem. The replay below computes those norms and strips the nonprimitive characteristics for 254 conductors through 511.

For clarity, the shell factor a_(k,p)=(2+cos(2πp/k))/3 equals (1−u ζ_k^p)(1−u ζ_k^(-p))/(1−u)². To distinguish two products, choose a divisibility-maximal unequal conductor k>3, a nonzero unequal signed phase, and a prime as above. The full cyclotomic Galois action over Q(√3) is available since 2 ramifies in that quadratic field but not in an odd cyclotomic field. Conjugate a prime above the chosen prime so the phase root reduces to u^-1. At k exactly that signed phase contributes positive valuation; any other conductor with positive valuation must have prime-to-residue-characteristic part equal to k and hence be a multiple of k. They are excluded by maximality. The denominator is a unit since its norm primes are 2 and 3. The coefficient difference cannot persist. At k=3 only the factor 1/2 remains. This recovers all reduced counts/weights, not the aliases already identified by growing blocks.

## An explicit separating time and observation precision

[Ramanujan's concurrent estimate](https://github.com/eliottcassidy2000/math/blob/44fa24423515310790793b24f7e61db03e5afa55/05-knowledge/results/ramanujan_fixed_heat_first_shell_and_uniform_time_20261212.md) also obtains a uniform time by a cyclotomic norm. The refinement here is to take the norm in the maximal real subfield and use that *the unscaled amplitudes themselves* lie in [0,1] under every embedding. This halves the field degree in the worst-case exponent and removes the extra conjugate factor 2.

Fix an odd common conductor multiple L for all candidate reduced k, a bound B on the sum of their nonnegative integer weights, and a bound H on the filter G. Put D=[Q(ζ_L+ζ_L^-1):Q], with D=1 if L=1, and let δ=6^(-BD). For each signature write A for the positive axis amplitude at its first shell. Then A≥3^(-B). Every conjugate of A lies in [3^(-B),1], and 6^B A is an algebraic integer. If A and A' differ, the norm of 6^B(A−A') is a nonzero integer. The other conjugates of A−A' have magnitude at most one, so |A−A'|≥δ.

Let q=exp(−2π²τ/3), x=q^(G²), and write the unshifted return as R=1+4A x+E. There are at most 9N lattice points at integer squared length N≥1. Since all mode weights have magnitude at most one, |E|≤54 x² for x≤1/2 (sum N x^(N−2) from N=2 is at most 6). Choose the explicit time
`τ = 3/(2π²)·[BD log 6 + log 128],   so q=δ/128.`
For equal filters G, the leading difference has size ≥4δ x and the two tails cost at most 108 q x. For unequal filters, use the smaller G, with x for the first signature and x'≤q x for the second. Then the second has |R'−1|≤31x' and the first tail is at most 54qx. In both cases
`|R−R'| ≥ 2 δ q^(H²).`
Therefore one specific critical time separates all signatures under the bounds. An absolute measurement error strictly less than δ q^(H²) permits unique recovery by comparing against the finite list. The bound can be extremely small; this is an explicit precision guarantee, not a claim of practical conditioning. No bounds means no uniform time/separation from this argument.

## Exact norm replay (JavaScript)
```js

const multiply=([a,b],[c,d])=>[a*c+3n*b*d,a*d+b*c];
const norm=([a,b])=>a*a-3n*b*b;
function divide(x,y){
 const z=multiply(x,[y[0],-y[1]]);
 const n=norm(y);if(z.some(a=>a%n!==0n))throw Error("nonintegral");
 return z.map(a=>a/n);
}
const u=[-2n,1n], phi={};let pw=[1n,0n],checked=0;
for(let k=1;k<=511;k++){
 pw=multiply(pw,u);
 if(k%2===0)continue;
 let z=[pw[0]-1n,pw[1]];
 for(let d=1;d<k;d+=2)if(k%d===0)z=divide(z,phi[d]);
 phi[k]=z;
 if(k<5)continue;
 let N=norm(z);if(N<0n)N=-N;
 for(let p=2;p<=k;p++)if(p===2||p===3||k%p===0) {
   const q=BigInt(p);while(N%q===0n)N/=q;
 }
 if(N<=1n)throw Error("no primitive divisor at "+k);
 checked++;
}
console.log(checked);

```
