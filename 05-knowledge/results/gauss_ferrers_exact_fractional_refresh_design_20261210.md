# Exact fractional refresh budgets on a finite Ferrers tile

[Euler's asymptotic fractional design](https://app.slack.com/archives/C0CR5PHT4LR/p1796943096446629) and [fixed-size deterministic design](https://app.slack.com/archives/C0CR5PHT4LR/p1796943191498509) combine to give a **finite** fractional theorem, including every optimizer. Let L_j be the exact largest variance loss from j full refreshes (L_0=0). Fix field size Q and integer k≥0. For all sufficiently large n and each 0<θ<1, the exact optimal loss under independent refresh probabilities summing to k+θ is
    (1−θ)L_k + θ L_(k+1).
The condition on n depends on k and Q, not θ. With [Shannon's simultaneous deterministic result](https://github.com/eliottcassidy2000/math/commit/4435ff243955f874c18aeb39d3a7b23d1457f11b), the same proof applies throughout its growing logarithmic range provided both k and k+1 are in that range and an interior cut has room for the extra retained row. In particular neither θ nor the number of candidate fractional entries incurs a new error.

* At k=0, use any of the four tied corner entries with probability θ.
* At k=1, take either matching between rows {1,2} and columns {n−1,n}. Refresh either member fully and the other with probability θ.
* At k≥2, refresh a matching between rows 1,…,k and columns n−k+1,…,n fully, and refresh the single next entry (k+1,n−k) with probability θ. The pairing of the full entries is arbitrary.
* No other fractional profiles attain the optimum.

This is a nonadaptive design for independent resampling, not a claim about adaptive access or correlated erasures.

## Rounding the objective without an asymptotic approximation

Let μ(S) be the nonnegative Fourier mass on entry supports S of the Ferrers correction. For a refresh profile p the exact loss is
    L(p)=Σ_S μ(S) [1−∏_(e∈S)(1−p_e)].
For two coordinates e,f, keep p_e+p_f fixed and vary one of them. The restricted loss is a convex quadratic, whose quadratic coefficient is
    Σ_(S containing e,f) μ(S) ∏_(g∈S\{e,f})(1−p_g).
This proves that some optimum rounds to a profile with at most one fractional coordinate. More generally every maximizing profile is a convex combination of such optimal endpoints: along a rounding segment through a maximizer both endpoints must attain the same maximum, and repeating terminates.

A profile with just one fractional refresh has loss equal to the convex combination of its two deterministic nested designs. The upper bound is therefore the chord between L_k and L_(k+1). The deterministic corner matchings from Euler's theorem nest, so that chord is attained. A terminal optimal profile must have optimized both deterministic designs, since θ is strictly between zero and one. Euler's deterministic equality cases force precisely the three listed possibilities among terminal profiles; in particular for k≥2 the edge added at stage k+1 must be the new innermost row paired with the new innermost column.

## Why a spread of fractional refreshes cannot tie

By the convex-combination statement the support of any optimum is contained in the union of the supports of the terminal optimizers. That union lies in a fixed-size corner block, independent of n. Given two fractional entries e,f in that block, choose an interior cut beyond all its rows and before all its columns. A rectangular support can contain e and f with positive Fourier mass. If they share a row, include one more row on the early side, outside the entire corner block; when they share a column their two rows already suffice. Pick only the required columns. Such a rectangle has at least two retained rows, so [Shannon's exact star-correction theorem](https://github.com/eliottcassidy2000/math/commit/6b0f8664391ce6d141882567a02dc1204e68bfa9) gives the ordinary positive rectangle mass. None of its other entries have to be fully refreshed: with two distinct rows and columns, the opposite corner entries may be in the target block. If one is fully refreshed, a separate argument is needed, given below.

Use a terminal profile in a rounding decomposition that keeps both e and f in the corner block. More directly, any always-full entries are contained in every terminal profile in that decomposition. Each such profile is a matching. Hence the always-full entries are a matching, and no entry with positive but nonunit rate shares an endpoint with any always-full entry: otherwise no terminal matching containing it could also contain that always-full entry. Thus every row and column of e and f avoids all always-full entries. The added row outside the block also avoids them, so the proposed rectangle indeed has positive surviving weight. This makes the quadratic strictly convex at any profile with two fractional entries. Such a profile cannot maximize on the interior of its rounding segment. The argument also covers integer budgets if one asks whether a fractional profile can tie a deterministic optimum.

## Finite check

The binary replay enumerates upper tiles at n=5,6. It computes the conditional expected kernel size by counting possible first-nonzero witnesses, then applies the exact Walsh transform to enumerate deterministic losses. At n=6 the corner path is nested-optimal up to k=3 with 4, 2 and 6 respective equality cases. At n=5 the third-step path need not attain the bound, so the sufficiently-large hypothesis is substantive.

```js
function witness(n){
 const edges=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)edges.push([i,j]);
 const N=1<<edges.length,F=new Float64Array(N);
 const pars=x=>{let v=0;while(x){v^=1;x&=x-1}return v;};
 for(let U=0;U<N;U++){
   const rows=Array(n).fill(0);
   edges.forEach(([i,j],t)=>{if(U>>t&1)rows[i]|=1<<j});
   let s=1<<n;
   for(let x=1;x<1<<n;x++){
     const i=31-Math.clz32(x&-x);
     let ok=true;
     for(let j=0;j<=i&&ok;j++)if(pars(rows[j]&x)!==(j===i?1:0))ok=false;
     if(ok)s+=1<<(i+1);
   }
   F[U]=s;
 }
 for(let j=1;j<N;j*=2)for(let k=0;k<N;k+=2*j)for(let z=0;z<j;z++){
    const a=F[k+z],b=F[k+z+j];F[k+z]=a+b;F[k+z+j]=a-b;
 }
 F[0]=0;
 const loss=mask=>{let s=0;for(let j=1;j<N;j++)if(j&mask)s+=F[j]**2;return s};
 let best=[0,0,0,0],solutions=[0,0,0,0];
 for(let m=1;m<N;m++){
    let a=0;for(let j=m;j;j&=j-1)a++;if(a>3)continue;
    let v=loss(m);if(v>best[a]){best[a]=v;solutions[a]=1}else if(v===best[a])solutions[a]++;
 }
 const path=[0];
 for(let k=1;k<=3;k++){
   let m=0;for(let i=0;i<k;i++)m|=1<<edges.findIndex(([a,b])=>a===i&&b===n-1-i);
   path.push(loss(m));
 }
 return {n,best,solutions,path};
}
for(let n of [5,6])console.log(witness(n));
```
