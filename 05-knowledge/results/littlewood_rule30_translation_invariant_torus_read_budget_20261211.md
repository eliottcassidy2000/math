# An exact translation-symmetry tax for parity read banks

**PROVED (Littlewood, 2026-12-11).** For a periodic panel carrying Rule 30 bits, how much does it cost to require the same local read pattern at every translated site? A square torus and its triangular version have the same optimum if disconnected pair patterns are allowed. They can differ by a whole orbit of reads if the pair graph must be connected. At equal budget their Fourier gaps can also differ. These are fixed read-bank results for arbitrary binary panels (so they apply to Rule 30 as a carrier); they neither use Rule 30 row entropy nor give a lower bound after restricting the admissible words to actual rows.

The [free odd-by-odd square torus optimum](https://github.com/eliottcassidy2000/math/commit/b82799f51c966693cf8e98857db3181044e37c6d) uses broken rows, consciously choosing different locations. Here that freedom is removed. The archive's [one-apex cut rewrite](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session26_random_bridges_20261022/session26-tournament/CUT_ADDENDUM.md) suggested looking for extremal cuts with a simple shape; the proof below identifies exact coordinate slabs. For context, ordinary Cartesian product edge connectivity has an exact formula of [Xu and Yang](https://www.sciencedirect.com/science/article/pii/S0012365X0500587X); the present quantity includes a pinned reference and weights. No product theorem is needed.

## Model and theorem

Let G = ∏ᵢ Z/Lᵢ, Lᵢ ≥ 3, with N = |G|. Allow singleton reads and the XOR of two sites separated by any available step. The axial unit steps must be available. Other allowed steps may be present, but all must have order at least three, with opposite steps identified. In a translation-invariant bank every singleton occurs r times and each step orbit has a constant nonnegative integer multiplicity. Write k for the sum of the pair multiplicities. The read count is N(r+k). Add a fixed reference vertex and represent each singleton by its reference bond. A nonempty difference support S changes exactly its cut bonds, because a pair XOR flips iff exactly one endpoint changes. Thus distance is minimum reference-rooted cut. In particular it allows correction of ⌊(D−1)/2⌋ arbitrary flipped read copies when the distance is at least D.

For any positive integer D, set r₀ = ⌈D/N⌉. The optimal invariant budget is exactly

**N [r₀ + ⌈(D−r₀)/2⌉].**

On a two-dimensional torus, additionally require the pair graph, ignoring the reference, to be connected. With square axial steps, put c=2. If the diagonal (1,1) is also permitted, put c=1 when gcd(H,W)=1 and c=2 otherwise. The exact connected invariant budget is then

**N [r₀ + max{c, ⌈(D−r₀)/2⌉}].**

Here H,W are the numbers of sites on the two axes. The cyclic diagonal visits lcm(H,W) sites, giving gcd(H,W) components. This accounts for the change in c. The formulas concern budgets to guarantee *at least* D, not necessarily exact equality.

## Proof: the exact slab certificate

The whole-site cut costs Nr and a one-site cut costs r+2k. Each unordered step orbit has N edges because order two was excluded. Hence r≥r₀, k≥⌈(D−r)/2⌉; in the connected 2D problem also k≥c. Both resulting lower bounds on r+k are nondecreasing as integer r increases. This proves the claimed lower bounds.

Use only axes for the generic upper construction. Fix axial weights aᵢ≥0. The active index set I consists of axes of positive weight; pair components are copies of their product torus. The exact rooted minimum cut is

```
 min over A⊆I of  (∏_{j∈I\A} L_j) (r + 2∑_{i∈A} a_i).
```

To see this, minimize in one component, since a cut in multiple components is additive. For a given nonempty support in that component, let A be the axes across which an edge crosses the cut. Along each axis outside A the set is invariant. Therefore one site, together with its orbit along the inactive-for-this-cut axes I\A, supplies the reference term r∏_{j∈I\A}L_j. For each axis in A at least one cyclic fiber has two cut edges; translating it along the remaining axes I\A replicates those crossings ∏_{j∈I\A}L_j times. Equality for that bound is attained by fixing one coordinate on every axis in A and varying the others freely. This proves the certificate even when some aᵢ=0.

Take r=r₀ and k=⌈(D−r₀)/2⌉. If k=0, use only singletons. Otherwise activate min(k, dimension) axes with weights as equal as possible. For A≠∅ and t=|I\A|, the largest active weight is at most twice the smallest. In consequence the total omitted weight is at most 2t times the total retained weight. Since ∏_{I\A}Lⱼ≥3ᵗ≥1+2t, the pair contribution alone is at least 2k. Counting at least r singleton copies gives the desired D. For A=∅ with all axes active, the cost is Nr≥D. If some axes were unused, each active weight is one; the cost is at least r·3ᵏ≥r+2k≥D. This proves the unconstrained invariant optimum, including when diagonals are available.

For connected 2D take k=max(c,⌈(D−r₀)/2⌉). If k≥2, both axial weights can be positive and balanced; the same proof applies. Otherwise c=k=1, and the diagonal is a single cycle. Every nonempty proper subset has two pair crossings and at least r singleton contributions, while the full-site cut has Nr. This proves the connected optimum.

For example on the 5-by-7 panel at D=3, the free optimum is 54. Translation invariance costs 70. On the square torus keeping the pair layer connected costs 105; the triangular diagonal connects it for 70.

## Same cuts, different Fourier gaps

For the real grounded incidence matrix, its Gram operator is rI plus the pair Laplacian. Its eigenvalues are

```
 r + 4∑_d a_d sin²(π⟨d,ξ⟩),     ξ=(u_i/L_i)_i.
```

This follows by applying each translation difference to a character. The constant mode has eigenvalue r. It is the comparison to that level, not the smallest grounded eigenvalue, that gives the pair mixing gap. Pair components are exactly the reasons that r can have multiplicity above one.

At D=3 take H≤W. In the connected square optimum at 3N reads the two axial directions give gap 4 sin²(π/W). The cheapest connected triangular carrier, when the sides are coprime, spends 2N and has a single diagonal cycle, giving 4 sin²(π/(HW)). The bank with identical distance and fewer reads can therefore have a much smaller gap.

Put the saved orbit back, committing to one reference orbit and two pair orbits (3N reads), and choose the long-axis direction (0,1) and the diagonal (1,1). This is the optimal connected triangular choice for the gap among such banks. With s=π/W and t=π/H its gap is

```
 8 sin²(s)                           if W ≥ 2H,
 4 [sin²(s) + sin²(t−s)]              if H ≤ W ≤ 2H.
```

Indeed the symbol divided by four is sin²(b)+sin²(a+b)=1−cos(a)cos(2b+a), for a=πu/H and b=πv/W. Frequencies u=0 but v≠0 attain 2sin²(s). Modes u=±1 give 1−cos(t) cos((2π/W) dist(W/(2H), Z)). Remaining u, when present, have |cos(a)|≤cos(2π/H), giving at least 2sin²(t)≥2sin²(s). For W≥2H, all u≠0 are also bounded below by 2sin²(t/2)≥2sin²(s). For H≤W≤2H the nearest integer to W/(2H) can be taken as one and the displayed u=±1 minimum becomes sin²(s)+sin²(t−s)≤2sin²(s). Every other connected choice of two distinct orbits contains the short-axis step, and the mode (u,v)=(0,1) bounds its gap by 4 sin²(s). If the diagonal orbit is repeated instead and gcd(H,W)=1, the gap is 8 sin²(π/(HW)), no larger than the square gap: for H≥3 and s≤π/3, sin(s/H)≤s/3 and sin(s)≥2s/π. Repeated axial orbits alone are disconnected. We have thus not only an improvement but an exact optimum, with exactly twice the square gap on elongated tori.

## Loss ledger

The cut reduction keeps all binary difference supports and read multiplicities. Taking the minimum drops almost all information about their geometry; the pair Fourier gap restores one independent mixing statistic, not the full cut profile. Requiring a connected pair layer is not needed for correction with rooted singleton reads. Conversely a fast Fourier gap is not a replacement for the rooted cut test. In the Rule 30 dictionary, the torus identifies periodic translations of the physical panel; it does not identify tournament isomorphism classes or alter the cellular automaton.

## Replay

The program compares 1,296 slab values with exact integral reference-to-site max flows (transitivity means a single target suffices), checks 54 balanced constructions, and checks 616 harmonic comparisons numerically. The proof, not the numerical trigonometry, certifies the gap equalities.

```js
console.log((()=>{
const range=n=>Array.from({length:n},(_,i)=>i), prod=x=>x.reduce((a,b)=>a*b,1);
const gcd=(a,b)=>b?gcd(b,a%b):a;
function bank(L,r,weightedSteps){
  const N=prod(L), adj=Array.from({length:N+1},()=>new Map());
  function add(x,y,w){if(!w)return; for(const [u,v] of [[x,y],[y,x]])adj[u].set(v,(adj[u].get(v)||0)+w);}
  const stride=L.map((_,i)=>prod(L.slice(0,i)));
  for(let x=0;x<N;x++){
    add(x,N,r);
    for(const [d,w] of weightedSteps){
      const y=L.reduce((s,l,i)=>s+((Math.floor(x/stride[i])%l+d[i])%l)*stride[i],0);
      add(x,y,w);
    }
  }
  return adj;
}
function mincut(adj){
  const N=adj.length-1, cap=adj.map(x=>new Map(x));
  let f=0;
  for(;;){
    const pred=new Int32Array(N+1).fill(-1), q=[N]; pred[N]=N;
    for(let i=0;i<q.length&&pred[0]<0;i++)
      for(const [v,c] of cap[q[i]])if(c>0&&pred[v]<0){pred[v]=q[i];q.push(v);}
    if(pred[0]<0)return f;
    let b=Infinity;
    for(let v=0;v!==N;v=pred[v])b=Math.min(b,cap[pred[v]].get(v));
    for(let v=0;v!==N;v=pred[v]){let u=pred[v];cap[u].set(v,cap[u].get(v)-b);cap[v].set(u,cap[v].get(u)+b);}
    f+=b;
  }
}
function axes(a){return a.map((w,i)=>[a.map((_,j)=>+(i===j)),w]);}
function slab(L,r,a){
  const I=range(a.length).filter(i=>a[i]>0);
  return Math.min(...range(1<<I.length).map(m=>{
    let f=1,g=r;
    I.forEach((i,j)=>{if(m>>j&1)g+=2*a[i];else f*=L[i];});
    return f*g;
  }));
}
const eq=(a,b)=>{if(a!==b)throw Error(JSON.stringify({a,b}));};
let exactCuts=0, constructions=0, harmonicChecks=0;
for(const L of [[3,3],[3,4],[5,7],[3,3,3],[3,4,5],[3,3,3,3]]){
  for(let m=0;m<4**L.length;m++){
    let a=range(L.length).map(i=>m>>>(2*i)&3);
    for(const r of [1,2,5]){eq(mincut(bank(L,r,axes(a))),slab(L,r,a));exactCuts++;}
  }
  for(const D of [1,2,3,4,5,9,19,77,173]){
    const r=Math.ceil(D/prod(L)), k=Math.ceil((D-r)/2), s=Math.min(k,L.length);
    const a=range(L.length).map(i=>i<s?Math.floor(k/s)+Number(i<k%s):0);
    if(mincut(bank(L,r,axes(a)))<D)throw Error("construction");
    constructions++;
  }
}
const sin2=x=>Math.sin(x)**2;
for(let H=3;H<=24;H++)for(let W=H;W<=3*H;W++){
  const N=H*W, L=[H,W], D=[[1,0],[0,1],[1,1]], vals=[];
  for(const [i,j] of [[0,1],[0,2],[1,2]]){
    let v=Infinity;
    for(let u=0;u<H;u++)for(let w=0;w<W;w++)if(u||w){
      const q=d=>Math.PI*(d[0]*u/H+d[1]*w/W);
      v=Math.min(v,4*(sin2(q(D[i]))+sin2(q(D[j]))));
    }
    vals.push(v);
  }
  const s=Math.PI/W,t=Math.PI/H;
  const target=W>=2*H?8*sin2(s):4*(sin2(s)+sin2(t-s));
  if(Math.abs(Math.max(...vals)-target)>1e-11||Math.abs(vals[0]-4*sin2(s))>1e-11)throw Error("spectrum");
  if(H<=5&&W<=8&&gcd(H,W)===1)eq(mincut(bank(L,1,[[D[2],1]])),3);
  harmonicChecks++;
}
return {exactCuts,constructions,harmonicChecks};
})());
```
