# Pinned sheets: one orientation minimizes every convex imbalance read

The [common floor and ceiling theorem](https://github.com/eliottcassidy2000/math/blob/5fce60facd458c75e1045b3553f0903fd66c1b62/research/gilbreath_pinned_sheet_range_simultaneous_extrema_cut_ratios_20261214.md) extends to the entire sorted score vector. A single free orientation minimizes every top-k signed-score sum, every common convex score penalty, and both ordinary and squared pairwise score distances. Every integer threshold has an exact formula using two cut deficiencies, including when the vertices have mixed parities.

## Slot construction

Let G=(V,E) be the free graph, m=|E|, f_v its degrees, p_v the contribution from pinned arrows, and b_v=p_v-f_v. A free orientation with t_v tails at v has signed score s_v=b_v+2t_v. Put f_v slots at v with labels b_v+2,b_v+4,...,b_v+2f_v. A slot at v can match any edge incident at v. Scan slots in increasing label order, keeping a slot exactly when the retained slots still have a matching (use one alternating-path search). After all slots, the matching uses m slots: assigning each edge to any of its endpoints shows full rank. Whenever the kth slot at v is kept, all earlier slots at v must have been kept: an earlier rejected slot had the same neighbors and was already unaugmentable with fewer constraints. Thus the chosen slots at v telescope from b_v to s_v.

In fact, after any prefix of this scan, the retained slots realize the maximum matching size in that prefix. Inductively, an augmenting path from the new slot raises the rank by one if it exists; the only other possible start would be a previously rejected slot, which would already have had an augmenting path before the new unmatched slot arrived. Thus the scan maximizes the number of slots in every label prefix. In order, its m selected labels are coordinatewise no greater than the ordered slot labels of any other full matching. For any convex real function phi, the marginal charge of a slot with label q is phi(q)-phi(q-2), nondecreasing in q. Summing those charges and adding the fixed sum of phi(b_v) proves the same orientation minimizes every such penalty, without knowing the objective first. This uses the equal score increment per free edge. Graph-orientation decreasing minimization has a general theory; compare [Frank and Murota](https://arxiv.org/abs/2007.09618). Here the slot order handles the vertex-dependent signed offsets directly.

## Exact parity-aware threshold curve

For integer h let H(h)=sum_v (s_v-h)_+. Put
```
c_0(v)=clip_[0,f_v](floor((h-b_v)/2)),
c_1(v)=clip_[0,f_v](ceil ((h-b_v)/2)),
D(c)=max_{S subset V} (|E(G[S])|-sum_{v in S}c(v)).
min H(h) = sum_v (b_v-h)_+ + D(c_0)+D(c_1).
```
The marginal charges are zero in the first prefix (label <=h), either zero or one in the second prefix (label <=h+1), and two elsewhere. The two prefix matching ranks are m-D(c_0) and m-D(c_1). Indeed, in the flow from unit free edges to endpoint capacities, a cut with vertex set S on the source side charges c(S) plus one per edge not internal to S, by optimally placing the edge-nodes. Max-flow gives that rank, including the empty cut. The number of charged slots at level at least one is D(c_0), and at least two is D(c_1). This is why rounding one capacity once does not in general yield the threshold curve.

The sum of the k largest entries of s is min_h (kh+H(h)), with an integer minimizer. Since one orientation realizes the pointwise minimum H, it minimizes every such sum; it also maximizes the bottom-k sums, since total score is fixed. Hence the theorem gives one genuinely least-spread sorted score vector under majorization, not merely a vector tied at both endpoints. The sum of all pairwise absolute distances is a nonnegative linear combination of top-k sums plus a fixed total term. Explicitly,
```
sum_{i<j}|s_i-s_j| = 2 sum_{k=1}^{n-1} top_k(s) - (n-1) sum_v s_v.
sum_{i<j}(s_i-s_j)^2 = n sum_v s_v^2 - (sum_v s_v)^2.
```
This connects the pinned-sheet cut to [pair-distance energy](https://github.com/eliottcassidy2000/abstract-structures/blob/8c7e147eccf1e92acd46c5725fb69f24b374c386/cards/marked-ray-escape/gilbreath-shared-driver-pair-energy.md) at the level of the same objective, not by identifying prime folds with free orientations.

### Minimum range is strictly weaker

On A,B,C,D,E pin A→B,A→C,A→D,C→B,D→B,C→E,E→D. Leave just CD free; AB is pinned, and other unspecified pairs are absent. The two score lists, sorted, are (3,2,0,-2,-3) and (3,0,0,0,-3). Both attain the optimal floor and ceiling, but their positive masses at h=0 are five and three, respectively, and their squared scores sum to 26 and 18 respectively. The free arrow D→C gives the universal optimizer. This remains a result for a symbolic sheet, not a bound on prime comparisons or a proof of Gilbreath.

## Replay

The following compares the matching optimizer and both cut deficiencies with every orientation on 6,114 pinned/free/absent graphs (all graphs on two through four vertices and 650 deterministic samples per size from five to seven).
```js
function audit(n, states){
 const F=[],p=Array(n).fill(0),d=p.slice();let j=0;
 for(let u=0;u<n;u++)for(let v=u+1;v<n;v++){
  const s=states[j++];if(s===1){F.push([u,v]);d[u]++;d[v]++}
  if(s>=2){const a=s===2?1:-1;p[u]+=a;p[v]-=a}
 }
 const b=p.map((a,i)=>a-d[i]),m=F.length;
 const slots=b.flatMap((a,i)=>Array.from({length:d[i]},(_,j)=>[a+2*j+2,i])).sort((x,y)=>x[0]-y[0]);
 const matched=Array(m).fill(-1);
 function add(k,seen){
  for(let e=0;e<m;e++)if(F[e].includes(slots[k][1])&&!seen[e]){
   seen[e]=true;if(matched[e]===-1||add(matched[e],seen)){matched[e]=k;return true}
  }
  return false
 }
 for(let k=0;k<slots.length;k++)add(k,Array(m).fill(false));
 if(matched.includes(-1))throw Error('matching');
 const best=b.slice();for(const k of matched)best[slots[k][1]]+=2;
 const ts=Array.from({length:2*n+1},(_,i)=>i-n),h=(a,t)=>Math.max(0,a-t);
 const direct=ts.map(()=>Infinity);
 for(let w=0;w<2**m;w++){
  const x=b.slice();F.forEach(([u,v],k)=>x[w>>k&1?u:v]+=2);
  ts.forEach((t,k)=>direct[k]=Math.min(direct[k],x.reduce((s,a)=>s+h(a,t),0)));
 }
 for(const [k,t] of ts.entries()){
  const def=(round)=>{
   const C=b.map((a,i)=>Math.min(d[i],Math.max(0,round((t-a)/2))));let max=0;
   for(let S=0;S<2**n;S++){
    let x=0;for(let i=0;i<n;i++)if(S>>i&1)x-=C[i];
    for(const [u,v] of F)if((S>>u&1)&&(S>>v&1))x++;
    max=Math.max(max,x)
   }return max
  };
  const predicted=b.reduce((s,a)=>s+h(a,t),0)+def(Math.floor)+def(Math.ceil);
  const got=best.reduce((s,a)=>s+h(a,t),0);
  if(predicted!==direct[k]||got!==direct[k])throw Error(JSON.stringify({n,states,t,predicted,got,want:direct[k]}));
 }
}
let tests=0,seed=1949;
for(let n=2;n<=4;n++){const m=n*(n-1)/2;for(let x=0;x<4**m;x++){audit(n,Array.from({length:m},(_,i)=>x>>(2*i)&3));tests++}}
for(let n=5;n<=7;n++){const m=n*(n-1)/2;for(let k=0;k<650;k++){
 const states=Array.from({length:m},()=>{seed=(1664525*seed+1013904223)>>>0;return seed>>>30});audit(n,states);tests++
}}
console.log(tests);

```
