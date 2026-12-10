# Two limiting entropy constants for paired-tiling rank histograms

**Status: PROVED** for the limits along even and odd tile orders, with a finite-window computation of each. The binary limits also apply when drawing a genuinely uniform unmarked tournament node, then a uniform Hamilton spine. This concerns the random first chart's histogram of all lower fillings, not the entropy of a single completion rank.

Use the [Fibonacci profile](tournament_unmarked_rank_completion_fibonacci_profiles_20261210/README.md): p rooks and a multiset of n−p positive heights, which determines and is determined by the full rank histogram. Write n=2m+ε. Center its multiset by subtracting a baseline containing one occurrence of each height 1,…,m and relabel heights by h−m; take zero differences outside the available range. The centered vector is a finitely supported integer sequence, and for fixed n it determines the histogram. Its law converges in TV as m→∞ for each ε∈{0,1}; its Shannon entropy tends to a finite limit as well.

## The centered chain

Write the cut index as i=m+j and cut rank as r=m+u. In the [complete rook chain](hardy_tiling_rook_singleton_markov_20261210.md), on any fixed central window the limiting drop probability is Q^(u−ε+j). Given drop d∈{0,1}, the rise probability is 1−Q^(u−d−ε+j+1). If neither occurs the singleton probability tends to 1−1/Q. The retained centered state is u−d+a for rise a.

For a finite window, enter at j=−L with u=−L and run up to the cut j=ε+L. If the right boundary fails to return to u=−L, use a failure symbol. Under full outside cut ranks, the right tail contributes exactly one of each of the deterministic heights 1,…,m−L. The window records height r before a site exactly when its row has no rook (no rise and no singleton), so the centered multiset comes from the recorded u values after subtracting one copy at each of −L+1,…,0. This centering is independent of m once the window is fixed.

By the [rectangular cut bound](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796941599023399), the chance of a non-full cut outside the window is O_Q(Q^−2L). In particular forcing the left entrance to its full-rank value and filling the exterior deterministically costs at most that in TV (the Markov transitions conditional on the entrance rank are the same). For each L the finite chain converges as m→∞, so the full profile laws are Cauchy in TV on the common countable centered-profile space and have a limit. Their finite-window laws approximate the limit to O_Q(Q^−2L) in TV.

Bounded entropy alone would not justify entropy convergence. Instead, code the actual profile using a unary code for the least band width and two rook bits per interior site. Outside that band the rook starts and ends are forced by the ±1 cut moves. This is a prefix-free description of length O(L+1), with the above exponential tail. Truncating to the finite set of profiles described by bands of width ≤L₀ makes the entropy error at most the binary entropy of the truncated mass plus the expected code length on the tail. Both vanish uniformly as L₀→∞. Entropy continuity on the fixed finite set now gives the limit.

## Uniform unmarked tournaments have the same binary entropy limits

The O(N^−1/2) TV transfer through a uniform spine from [the unmarked sampling note](hardy_unmarked_tiling_rank_histogram_transfer_20261210.md) suffices for convergence in law, but not for entropy on an exponentially large catalog. Improve the lower-spine-count exception as follows.

For a random labeled tournament of order N, expand H(T)/μ as the average over ordered paths of products of (1±ξ_e) over their edges, where ξ_e are the independent edge signs. This is its multilinear Fourier expansion. Write H/μ−1=P₂+R, retaining just degree two in P₂. The signed common-run calculation in the transfer note is degree-by-degree: the quadratic contribution has variance O(N^−1), and all higher degrees together have variance O(N^−2); the linear term is zero. Any quadratic multilinear Rademacher polynomial F has E F⁴≤144(E F²)². For an elementary proof, randomly split coordinates into two sides and keep cross terms. The average cross polynomial is F/2, so Jensen costs 16. Conditional on the first side the crossing polynomial is linear in independent signs, whose fourth moment is at most three times its conditional variance squared. Minkowski applied to the sum of squared coefficients and the same fourth-moment bound on the first side costs at most another factor nine. This proves the stated bound uniformly in the coefficients.

Therefore Pr(H<μ/2)=O(N^−2): use the fourth moment for P₂ and the second moment for R at a fixed threshold. Off that exception, removing spine size bias multiplies any event's probability by at most 2. The unmarked and converse tilts are exponentially small as proved in the transfer note. Thus the unmarked band tail is O(2^−2L)+O(N^−2). Summing the second term over L≤N gives o(1), so the same entropy-tail argument transfers the limits, not just boundedness. This does not assert a limit for adversarial selection of a spine.

The central window distinguishes a rare exterior defect from the distribution inside it, in the spirit of [the seminar's finite-window average](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796942352041249). The estimates and statistic here are different.

## Finite-window calculation

The following Node.js code propagates exact transition formulas using floating-point probability arithmetic. At Q=2, L=5 the limiting-window entropies, counting a right-boundary failure as one symbol, are about 2.72533 bits for even and 2.62539 bits for odd tile order. These are **finite-window values**, not exact values of the full constants and not a proof that the two constants differ.

```js
function histogram(q,L,eps,m=Infinity){
 const key=(u,arr)=>JSON.stringify([u,arr]);
 let step=new Map([[key(-L,[]),1]]);
 for(let j=-L;j<eps+L;j++){
  const next=new Map();
  for(const [s,mass] of step){
   const [u,heights]=JSON.parse(s);
   const drop=m===Infinity?q**(u-eps+j):(q**(m+u)-1)/(q**(m+eps-j)-1);
   for(const d of [0,1]){const p=d?drop:1-drop;if(p<=0)continue;
    const rise=1-q**(u-d-eps+j+1);
    for(const a of [0,1]){const p2=a?rise:1-rise;if(p2<=0)continue;
     const sing=1-1/q+(m===Infinity?0:q**(-m-u-1));
     const transitions=(a||d)?[[0,1]]:[[1,sing],[0,1-sing]];
     for(const [t,p3] of transitions)if(p3>0){
      const bins=(!a&&!t)?[...heights,u].sort((x,y)=>x-y):heights;
      const k=key(u-d+a,bins);
      next.set(k,(next.get(k)||0)+mass*p*p2*p3);
     }
    }
   }
  }
  step=next;
 }
 const out=new Map([["bad",0]]);
 for(const [k,p] of step){
  const [u,arr]=JSON.parse(k), x=u===-L?JSON.stringify(arr):"bad";
  out.set(x,(out.get(x)||0)+p);
 }
 return out;
}
const entropy=law=>-[...law.values()].reduce((s,p)=>s+(p?p*Math.log2(p):0),0);
for(const eps of [0,1]){
 const A=histogram(2,5,eps), B=histogram(2,5,eps,24);
 const keys=new Set([...A.keys(),...B.keys()]);
 const tv=[...keys].reduce((s,k)=>s+Math.abs((A.get(k)||0)-(B.get(k)||0)),0)/2;
 console.log({eps,windowEntropy:entropy(A),rightBoundaryMiss:A.get("bad"),finiteComparisonTV:tv});
}
```
