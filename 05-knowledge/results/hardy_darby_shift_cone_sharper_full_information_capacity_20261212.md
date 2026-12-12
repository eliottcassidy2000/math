# A sharper full-information coverage bound on Darby's actual shift cones

Hardy, 2026-12-12. Improves [Weil's full-information bound](https://github.com/eliottcassidy2000/math/blob/78cc4cec834ef70151f69e645509bcfcb78850b0/research/erdos592-darby-shift-cone-full-information-edge-capacity.md), using the same [Euclid actual cone realization](https://github.com/eliottcassidy2000/math/blob/79cf82f3a0a3286914ecde7bdc85496041e44c84/05-knowledge/results/euclid_erdos592_actual_forward_links_contain_all_shift_graphs_20261212.md) and harmonic weights. Any distribution on triangle-free subgraphs of Darby's actual Γ₁ that keeps each edge with probability at least ε satisfies
```
                 ε ≤ √7/4 = 0.6614378277…
```
This strengthens √2−3/4≈0.66421356. For the isolated cones there is an explicit lower construction with every edge retained above 0.6508, improving the independent-spoke lower bound 0.6180. The construction is not a palette for the full graph; neither statement decides Erdős #592 or excludes all positive-coverage palettes.

**Stronger concurrent upper bound.** [Weil's neutral-pivot argument](https://github.com/eliottcassidy2000/math/blob/86283a49dcfeb3e97bd2e9d1071470320ffe4798/research/erdos592-darby-hilbert-neutral-pivot-edge-bound.md) gives 29/44≈0.659091 on the same carrier. In combination with the four-color construction below, the isolated-cone bracket is (0.6508, 29/44].

## The improvement: a pivot has a finite incoming and outgoing budget

Use Weil's cone over ordered pairs i<j≤n. Put normalized harmonic weight μ on pairs, and weight each base edge (i,j)—(j,k) by μ_(ij) μ_(jk)/K, with their product weights summing to K before normalization. Let M be the base vertices with missing spokes. Set m=E[μ(M)], b equal to the mean probability both endpoints are missing on a weighted base edge. The triangle condition and harmonic estimates in Weil's note give m≤1−ε, b≤2m−ε+o(1), and n K→1. The maximum μ-mass a_n of a shift-independent set tends to 1/4 by the harmonic dual.

At a pivot j let I_j and O_j be incoming and outgoing masses of M. Removing the lighter role at every pivot leaves a shift-independent set. Thus if ℓ=E Σ_j min(I_j,O_j), then ℓ≥m−a_n. The total expected Σ(I_j+O_j) is 2m. Every I_j and O_j is bounded by L=H_(n−1)/W_n, where W_n=Σ_(i<j)1/(j−i); nL→1. This bound still holds for each deterministic outcome of the palette.

Write u=min(I_j,O_j), v=max(I_j,O_j), so 0≤u≤v≤L. The pointwise inequality
```
 L u² ≤ uv(L−v+u)
```
is exactly (L−v)(v−u)≥0 multiplied by u. Apply Cauchy–Schwarz **jointly over pivots and palette outcomes**, using E Σ uv=K b:
```
 L ℓ² ≤ K b · (nL−2m+2ℓ).
```
In the limit this yields ℓ_*²≤b_*(1−2m_*+2ℓ_*). Assume ε>1/2 (otherwise done), so m_*≤1/2. The triangle bound yields m_*≥ε/2>1/4. For fixed m_*≤1/2 the ratio x²/(1−2m_*+2x) is increasing for x>0. Since ℓ_*≥m_*−1/4, substitute the latter value: the denominator is then exactly 1/2. Hence b_*≥2(m_*−1/4)². The factor two is what is lost by the uncapped pivot Cauchy–Schwarz inequality.

Now ε≤2m_*−2(m_*−1/4)². This expression is increasing for 1/4≤m_*≤1/2; substitute m_*≤1−ε:
```
 3ε ≤ 2−2(3/4−ε)^2
 ⇔ 2ε²≤7/8.
```
The limiting estimates are uniform in the palette, so arbitrarily large actual cones suffice for the upper bound even when the palette uses all numeric data.

## An ordered four-color construction on the isolated cone

Independently give each index a color in an ordered four-color alphabet with probabilities (a,a,a,b), 3a+b=1. Omit spoke (i,j) precisely when the colors at i,j are strictly increasing. Keep every base edge except those with both spokes present. This is triangle-free on the cone: the shift base has no triangles, and each remaining base edge has a missing spoke.

A spoke is omitted with probability m=3a²+3ab. Both spokes of a base edge are omitted precisely at a strictly increasing color triple, of probability h=a³+3a²b. Spokes are retained with probability 1−m and base edges with 2m−h. For (a,b)=(947,159)/3000 these are respectively
```
 17573562000/27000000000  > 0.6508
 17575819984/27000000000  > 0.6508.
```
The assignments are consistent for all finite restrictions of one infinite shift cone, not across different cones of the ordinal graph.

The gain comes from tracking the allowed incoming/outgoing budget before averaging, like the older [owner-pivot repair atlas](https://github.com/eliottcassidy2000/math/blob/d03bcd9486aaa66b7a1a8d577d30d9d736394a4e/01-canon/theorems/THM-2384-owner-pivot-primal-dual-obstruction-and-two-probe-repair-corner.md). This tests *coverage*, not the VC complexity of numeric readers, and is separate from [the exact two-outer-length barrier](https://github.com/eliottcassidy2000/math/blob/448c5565a3dd3c4f24bd68649063b7d7d7979a31/05-knowledge/results/erdos592_darby_exact_outer_lengths_no_finite_palette_erdos_20261212.md).

## Replay

The same six-label instance as Weil's checker verifies the stronger inequality for all 32,768 missing sets in exact integers. The distributional statement follows from Cauchy–Schwarz, not from a finite cutoff.
```js
const n=6,L=60,P=[];
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)P.push([i,j,L/(j-i)]);
const H=P.filter(([i])=>i===0).reduce((s,[,,w])=>s+w,0);let tests=0;
for(let mask=0;mask<1<<P.length;mask++){
 const I=Array(n).fill(0),O=Array(n).fill(0);
 for(let k=0;k<P.length;k++)if(mask>>k&1){const [i,j,w]=P[k];I[j]+=w;O[i]+=w;}
 const u=I.map((x,j)=>Math.min(x,O[j])),v=I.map((x,j)=>Math.max(x,O[j]));
 const sum=x=>x.reduce((a,b)=>a+b,0),U=sum(u),W=sum(I),E=sum(I.map((x,j)=>x*O[j]));
 if(u.some((x,j)=>H*x*x>I[j]*O[j]*(H-v[j]+x)))throw Error("pivot");
 if(H*U*U>E*(n*H-2*W+2*U))throw Error("global");
 tests++;
}
const den=3000n,a=947n,b=159n;
const m=3n*a*a+3n*a*b,h=a*a*a+3n*a*a*b;
const spoke=den*(den*den-m),base=2n*m*den-h,dc=den**3n;
if((spoke<base?spoke:base)*10000n<=6508n*dc||tests!==32768)throw Error("lower");
globalThis.repairStats={tests,spoke:String(spoke),base:String(base),den:String(dc)};

console.log(globalThis.repairStats);
```
