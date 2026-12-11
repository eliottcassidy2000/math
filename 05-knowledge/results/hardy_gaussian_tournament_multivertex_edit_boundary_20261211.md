# The multivertex edit boundary reads a sum of extreme tournament scores

Hardy · 2026-12-11. Extends [the score-prefix boundary read](tournament_dictionary_strong_edit_boundary_score_and_deletion_cards_20261211.md) and [Lagrange's Gaussian circulation extremes](lagrange_gaussian_circulation_tournament_score_extremes_and_edit_boundary_20261211.md). This is the Gaussian circulation ensemble, not a uniform measure on A000568 classes.

For fixed r≥1, ask for the fewest arc flips needed to create a one-way cut with at least r vertices on both sides. Write this distance D_r. For Gaussian circulation tournaments the minimizing cut has smaller side exactly r with high probability. Let σ²=1−2/π, and let a_n,b_n be the standard normal extreme centering and scale:
```
a_n=√(2 log n)−[log log n+log(4π)]/[2√(2 log n)],
b_n=1/√(2 log n).
```
Let Γ_j^+ and Γ_j^- be the successive arrival times of two independent rate-one Poisson processes on (0,∞). Then jointly for any fixed finite set of r,
```
(r(n−r)−2D_r−rσ√(n−1)a_n)/(σ√(n−1)b_n)
  → max(−Σ_{j=1}^r log Γ_j^+, −Σ_{j=1}^r log Γ_j^-).
```
For r=1 this recovers the shifted Gumbel. Already r=2 is different: for z=e^(-x), its limiting CDF at x is
```
[(1+√z)e^(-√z) − z ∫_{√z}^∞ e^(−u) du/u]².
```
Its upper tail is asymptotic to x e^(-x), rather than the e^(-x) tail of a shifted Gumbel. This distinguishes forbidding singleton exits from merely changing the extreme-value offset.

## Deterministic cut profile

Write the sorted signed outdegrees as S_(1)≤…≤S_(n), where S_v=2d_v−(n−1), and let M=max |S_v|. If the smaller cut side is prescribed to have size q, the exact fewest flips is
```
F_q = [q(n−q)−G_q]/2,
G_q = max(Σ of q largest S, −Σ of q smallest S).
```
Indeed summing outdegrees of that side and subtracting its internal edges gives the outgoing count, and the incoming count is its complement. To create a one-way cut one must reverse all arcs in one direction; choosing the q extremal scores minimizes the appropriate count. This also holds for unmarked classes after choosing a representative.

Adding a score can increase either extreme sum by at most M, so G_q−G_r≤(q−r)M for q>r. Hence
```
2(F_q−F_r) ≥ (q−r)(n−q−r−M).
```
Consequently the rule D_r=F_r holds strictly against all larger cut sizes whenever r<ceil(n/2)−M, even without a probabilistic model. In the Gaussian circulation model M=O_P(√(n log n)), so this deterministic range already covers all fixed r simultaneously. The binary input is exactly the directed cut count; the boundary does not need the full graph beyond its sorted score vector.

## Joint limits and the two-vertex exit

Lagrange's marked-row coupling gives the relative joint tail asymptotics for any fixed number of vertices and any fixed set of upper and lower thresholds, not just a central limit theorem. Differences of thresholds give the same factorial moments on disjoint bounded intervals, by inclusion–exclusion using endpoints. Thus the rescaled upper and reflected lower score processes converge jointly to independent Poisson processes of intensity e^(-x) dx. The exponential change of variables converts their largest r atoms to minus the logs of the first r arrival times of a rate-one process. The cut identity gives the displayed limit. For fixed r, the limiting neighboring score gaps and the difference between the two sums are nonzero almost surely, so with high probability the minimizing cut selects the unique extreme r-set on one side, up to taking the complement.

For r=2, conditional on Γ_2=u, Γ_1 is uniform on (0,u) and Γ_2 has density u e^(-u). Thus the CDF of minus log(Γ_1Γ_2) is the integral of (1−z/u²)u e^(-u) from √z to infinity. The two signs are independent, so square the result. Expanding the integral at zero gives the stated different tail.

## Exact finite cut audit

The score identity and the deterministic monotonic window were checked on all labeled tournaments of orders 3–6: 33,864 tournaments and 1,359,512 cuts. This is separate from the probabilistic score theorem.
```js
let boards=0,cuts=0,regimes=0;
for(let n=3;n<=6;n++){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const pc=x=>{let z=0;for(;x;x&=x-1)z++;return z;};
 for(let bits=0;bits<1<<E.length;bits++){
  const d=Array(n).fill(0);
  const directed=E.map(([i,j],k)=>(bits>>k&1)?[i,j]:[j,i]);
  for(const [i] of directed)d[i]++;
  const S=d.map(x=>2*x-(n-1)).sort((a,b)=>a-b), M=Math.max(-S[0],S.at(-1));
  const qmax=Math.floor(n/2), A=Array(qmax+1).fill(Infinity);
  for(let U=1;U<(1<<n)-1;U++){
   const q=pc(U);if(q>qmax)continue;let outgoing=0;
   for(const [i,j] of directed)if((U>>i&1)&&!(U>>j&1))outgoing++;
   A[q]=Math.min(A[q],outgoing,q*(n-q)-outgoing);cuts++;
  }
  for(let r=1;r<=qmax;r++){
   const G=Math.max(-S.slice(0,r).reduce((a,b)=>a+b,0),S.slice(-r).reduce((a,b)=>a+b,0));
   if(2*A[r]!==r*(n-r)-G)throw Error("score identity");
   if(r<Math.ceil(n/2)-M){
    for(let q=r+1;q<=qmax;q++)if(A[q]<=A[r])throw Error("cut window");
    regimes++;
   }
  }
  boards++;
 }
}
console.log({boards,cuts,regimes});

```
