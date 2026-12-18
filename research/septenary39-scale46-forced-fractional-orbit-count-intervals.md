# Scale 46 forces six tight orbit-count intervals

The distinct-bank relaxation has exact maximum [369/8](https://github.com/eliottcassidy2000/math/blob/a73e178b468ce67a4c3d17779ef0a8b2cbd6a518/research/septenary39-fractional-distinct-sharp-369-over-8.md). At integer scale 46, any unweighted bank must use the following numbers of named rows from the six zero-score **full Fano orbits**, whether or not the bank itself has any symmetry:
```
orbit      size   allowed number of rows
1235476      56       40–50
1245637     168       73–92
1275463      56        0–8
1342756     168       56–72
1342765     168      122–144
1453276      42        0–12
```
These are necessary bounds, not all simultaneously attainable combinations. They are narrower than simply leaving those six orbits unconstrained.

## Exact inverse with a single nonnegative slack register

Average the distinct bank over the full group, writing x_g∈[0,1] for the selected fraction of each orbit; in the original bank its row count is |orbit g|x_g. Let x* be the fractional optimum above and w_g the orbit's seven-cell score. Define δ_g=1−x_g if w_g>0, δ_g=x_g if w_g<0. Both are nonnegative and the exact dual gap gives Σ |w_g|δ_g=18. For the six zero-score orbits read cells **0,1,2,4,9,36**, giving the 6×6 matrix C below. Solve for the difference from x* by applying C⁻¹ to these six marked rows:
```
x_zero = x*_zero − C⁻¹D_read/8 + Σ_(w_g ≠ 0) |w_g| δ_g · C⁻¹ A_g/read / w_g.
```
Here A_g/read means the vector of that orbit's six marked counts. The sign is the same for positive and negative w_g after division by w_g. Thus each coordinate is a fixed base plus 18 times a convex combination of a finite list of signed perturbation ratios. Taking the extrema (and clipping to [0,1]) yields the intervals. In particular the six zero-score fractions at the fractional maximum are uniquely forced, since C is invertible and that gap is zero.

## Replay

Use `all` and `desired` from the [seven-cell proof](https://github.com/eliottcassidy2000/math/blob/7cc686f9f3531dde1d3fedb1df72081b3cc97520/research/septenary39-distinct-scale-forty-and-universal-upper.md). The matrix H below is −adj(C) so H/338688=C⁻¹. Compare rational endpoints by integer cross products; ceiling and floor are applied only to the final selected row counts.

```js
const R=[0,1,2,4,9,36],H=[[46080,-73440,17280,-4320,-13824,40320],[-1920,-19872,34560,5472,576,5376],[11520,34560,-38016,51840,-3456,-32256],[9600,57024,-3456,-13248,-2880,-26880],[-9600,-14688,3456,-864,2880,26880],[-36864,58752,-13824,3456,44928,-32256]],div=338688;
const zero=all.filter(g=>!g.w),x=[75,48,6,37,76,18];
const dot=(u,v)=>u.reduce((s,a,i)=>s+a*v[i],0);
for(let i=0;i<6;i++)for(let j=0;j<6;j++)
 if(dot(H[i],R.map(k=>zero[j].C[k]))!==(i===j?div:0))throw Error("inverse");
const cmp=(a,b)=>a[0]*b[1]-b[0]*a[1];
const L=H.map((h,i)=>{
 const d=dot(h,R.map(k=>desired[k])), n=zero[i].C.reduce((s,x)=>s+x,0)/35;
 const G=all.filter(g=>g.w).map(g=>{const k=dot(h,R.map(j=>g.C[j]));return [Math.sign(g.w)*k,Math.abs(g.w)];}).sort(cmp);
 const endpoint=([a,b])=>[n*(x[i]*div*b-12*d*b+1728*a),96*div*b];
 const [a,b]=endpoint(G[0]),[c,e]=endpoint(G.at(-1));
 return [Math.max(0,Math.ceil(a/b)),Math.min(n,Math.floor(c/e))];
});
if(JSON.stringify(L)!=="[[40,50],[73,92],[0,8],[56,72],[122,144],[0,12]]")throw Error("orbit count bounds");
```

This registers the actual named occupancy quotas a scale-46 construction must respect. It does not prove or disprove scale 46.
