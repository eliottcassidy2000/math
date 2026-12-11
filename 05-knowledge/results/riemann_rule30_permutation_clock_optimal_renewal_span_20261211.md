# Optimal physical spans for independent masks on a permutation clock

2026-12-11. The [independent-mask Hamilton compiler](https://github.com/eliottcassidy2000/math/commit/5f187203b5e322630909b560504f8c88eaed0759) can be realized on an anchored Rule 30 mask clock wherever its L=2^m consecutive phases are a permutation of the m-bit masks. This note uses that permutation property only. It does not assert that any fixed raw consecutive sample has the independent-mask law, nor that the given permutation clock continues past a verified physical range.

Given a fixed rightward starting row and n independent uniform desired masks, put each mask at its first strictly later occurrence. This greedy lift is the pointwise minimum span for that mask tape. Its successive spacings are **independent uniforms on {1,…,L}**. In particular the average span is n(L+1)/2 instead of approximately nL for one independent pick in each preallocated block. The exact worst-case span for the independent law remains nL.

## The finite-horizon optimum is an exact total variation distance

Write U_0 for the starting phase, and U_1,…,U_n for the uniform independent desired phases obtained by inverting the permutation. The greedy gaps are the positive representatives D_i of U_i−U_(i−1) mod L. The map from the phase tape to (D_1,…,D_n) is bijective, so the gaps are independent uniforms. Every other increasing lift is coordinatewise at least as large, by induction on the positions.

Fix a physical horizon H≥n inside the stable clock. A tape is feasible precisely when S_n=Σ D_i≤H. The number of feasible tapes is

    Σ_(j≥0) (−1)^j binom(n,j) binom(H−jL,n),

with out-of-range binomial coefficients zero. This is just inclusion–exclusion on the upper bounds D_i≤L in the positive-composition count. Among all distributions on physically realizable, increasing n-row samples inside H, the minimum total variation distance of the induced mask tape from the independent-uniform law is

    Pr(S_n>H).

Indeed every such distribution is zero on the infeasible tapes. Conditioning iid on feasibility gives exactly this distance, and greedy lifting realizes it. Operationally one can sample the feasible tapes by rejection or by ranking bounded compositions. If H<n there is no increasing n-row sample. Exact iid for a deterministic horizon is possible only when H≥nL: the tape constantly equal to the starting phase has positive probability and forces every gap to equal L.

For L≥2 let μ=(L+1)/2 and σ²=(L²−1)/12. At H=floor(nμ+xσ√n), the optimal distance tends to 1−Φ(x), even for L varying with n; the standardized individual gaps are uniformly bounded, so the triangular-array CLT applies. At H=ceil(nμ+L√(n log n)), Hoeffding gives distance at most n^(−2). Thus for n=(m+1)(log(m+1)+c) the physical horizon (1/2+o(1))n2^m suffices to transfer any independent-mask distributional limit. This total variation claim alone does not transfer unbounded moments.

## The span cutoff is asymptotically independent of short end windows

There is more information at the CLT-scale cutoff, where the global mask tape is no longer close in total variation. Let E be the observed first and last k mask phases with k=o(n) and 1≤k<n/2. Then for fixed x,

    Pr(S_n≤floor(nμ+xσ√n) | E) → Φ(x) in L¹.

To see this, the end phases fix the first k gaps and the last k−1 gaps. The intervening bridge runs from U_k to U_(n−k+1). Given the end phases, its first n−2k gaps remain independent uniforms, with joint law independent of E; only its last gap is forced by the bridge's sum modulo L. The end-gap sum fluctuates by O_P(L√k) around its deterministic mean (all original gaps are independent before conditioning), and the forced bridge gap is bounded by L. On the L√n scale both are negligible. Comparing the independent interior sum at x−δ and x+δ, then using the conditional probability that the perturbation exceeds δ and sending δ to zero, gives the asserted conditional convergence.

Consequently the conditional law of the two end windows given physical feasibility is asymptotically unchanged in total variation for any fixed x. This also transfers any statistic approximable in probability by such end observables, even if the *full* mask tape has distance approaching 1−Φ(x). This is a generic endpoint stability statement; applying it to a specific coupon-critical Hamilton count at CLT-scale span requires verifying that count's endpoint approximation.

## Exact replay

For L=4, n=4, H=10, there are exactly 150 feasible independent tapes out of 256. The conditional bridge fibers all have the expected size.

```js
const L=4,n=4, H=10;
const choose=(a,b)=>{if(a<b||a<0)return 0;let v=1;for(let j=1;j<=b;j++)v=v*(a-j+1)/j;return v;};
const hist=Array(n*L+1).fill(0), bridge=new Map();let legal=0;
function visit(A){
 if(A.length<n){for(let x=0;x<L;x++)visit([...A,x]);return;}
 let last=0,sum=0,gaps=[];
 for(const x of A){const d=((x-last+L)%L)||L;sum+=d;gaps.push(d);last=x;}
 hist[sum]++;legal+=Number(sum<=H);
 const key=[A[0],A[n-1]].join(",");
 const sig=gaps.slice(1,-1).join(",");
 if(!bridge.has(key))bridge.set(key,new Set());
 bridge.get(key).add(sig);
}
visit([]);
const formula=Array.from({length:n+1},(_,j)=>(-1)**j*choose(n,j)*choose(H-j*L,n)).reduce((s,x)=>s+x,0);
if(legal!==formula||hist.reduce((s,x)=>s+x,0)!==L**n||[...bridge.values()].some(S=>S.size!==L**(n-2)))throw Error("renewal bridge");
console.log({legal,total:L**n,bridgeFibers:bridge.size});
```
