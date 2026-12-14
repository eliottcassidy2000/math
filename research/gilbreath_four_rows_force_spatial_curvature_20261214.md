# Four comparison rows already force a spatial sign change on actual prime bands

The [coarse resonant mass inequality](https://github.com/eliottcassidy2000/math/blob/bc11821b111546f3fed66dcf3cd6ca9f55c11792/research/gilbreath_resonant_plateau_coarse_difference_prime_gap_mass_20261214.md) was framed for a fixed-height plateau, but its proof uses only that the output heights are nonnegative. Choosing a growing stride and reading **all prefixes of a common sign chart**, rather than just the terminal row, removes the plateau assumption and also removes the need to hypothesize a positive proportion of resonant rows.

**Theorem.** Fix 0≤u<v≤1. For sufficiently large N the first four comparison rows over the actual odd-prime half-gap band [N^u,N^v] cannot each be spatially constant or spatially alternating. The choice may differ by row, including signs chosen freely at ties. Thus some one of the first four rows must change its adjacent-product sign (the corresponding signed-diamond curvature) somewhere inside the band. This does not say the change occurs on the prime-2 wall or determine how a growing collar transports it.

## Resonant charge for any nonnegative row

On a sign-homogeneous chart write the j-th comparison as ε_j J^(a_j)(S−1) where J multiplies by (-1)^column and a_j∈{0,1}. Put θ_t=sum_{j<t}a_j mod 2 for t=0,...,s. Move the gauge to the right by SJ=−JS. The exact depth-s row y_s factors, up to one global sign, as

    y_s = (S−1)^k (S+1)^(s−k) J^θ_s g,
    k=#{0≤t<s: θ_t=θ_s}.

Use the [constant-diamond stencil](https://github.com/eliottcassidy2000/math/blob/869fa612aa9e6e647e74b4078666081f40daea67/research/gilbreath_odd_prime_row_curvature_period_veto_20261214.md) with the final gauge pushed across the input rather than across the output. All entries of y_s have one nonnegative sign since they are absolute differences. Apply (1+S+...+S^(q−1))^k and sum the absolute values over the fitting output interval. Each central output contributes its full mass q^k y_s(i) to this sum. The same operator on the input is (S^q−1)^k(S+1)^(s−k)J^θ_s, whose absolute coefficient sum is at most 2^s. Therefore

    q^k · (sum of y_s(i) in the interval trimmed by k(q−1) at both ends)
      ≤ 2^s · (sum of g over the input interval).

No assumption that y_s is contained in {0,h}, or even that heights are bounded, was used.

## Five prefix phases force a resonance twice

If the first four rows had the asserted spatial forms, one of the five bits θ_0,...,θ_4 would occur at least three times. Use the prefix ending at its third occurrence. For its length s≤4 we have k≥2. Choose fixed a,b with max(u,v/2)<a<b<v and use q=floor(N^a/16). The trim by k(q−1) does not touch [N^a,N^b] for large N. The [unconditional actual-prime affine-rank theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/4f18045a987e35a758d504e2a0694c1a36db321e/abstract-concepts/gilbreath-growing-affine-rank-and-fold-cube-divided-carry.md) with width one supplies at least one odd entry of y_s there. The left side of the charge is at least q², while the right side is O(N^v log N) by the prime number theorem. This contradicts 2a>v. The proof uses the same four-row chart throughout; choosing a different gauge for each endpoint would not model the signs of the actual fold.

More generally for any single prefix of subpower depth s≤N^τ with τ<a<b<v, choose q=floor(N^a/(4 max(1,s))). The same argument, when the affine-rank theorem applies on [N^a,N^b] (it does if τ<b with slack), gives k log q≤s log 2+v log N+O(log log N). Thus even a single genuinely homogeneous deep chart can only resonate at a fraction of order 1/log N above logarithmic depth. Using every prefix is what gives the fixed four-row unconditional obstruction. Separating a power band into any fixed number of disjoint narrower power subbands also forces the number of curvature-defect addresses in the first four rows to tend to infinity. Neither conclusion is a lower bound on how those defects hit one chosen origin.

The following replay checks the phase/gauge identity (not the analytic prime input).

```js
function step(a,s){return a.slice(1).map((v,i)=>v+s*a[i]);}
for(let s=1;s<=12;s++)for(let mask=0;mask<1<<s;mask++){
 const g=Array.from({length:s+10},(_,i)=>(7*i*i+3*i+1)%23);
 let y=g.slice(),theta=0,k=0,outer=mask.toString(2).replaceAll('0','').length%2;
 for(let t=0;t<s;t++){if(theta===outer)k++;theta^=mask>>t&1;y=step(y,-1).map((v,i)=>(i%2&&(mask>>t&1)?-v:v))}
 let w=g.map((v,i)=>i%2&&outer?-v:v);for(let t=0;t<s;t++)w=step(w,t<k?-1:1);
 if(y.join()!==w.join()&&y.join()!==w.map(v=>-v).join())throw Error('incorrect prefix factorization');
}
console.log('8,190 phase words through depth twelve checked up to global sign');
```
