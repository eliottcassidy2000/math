# Exact triangle flux can save only one chord query, and taking its magnitude can lose even that

Fix a directed Hamiltonian spine, the complete ordered two-sided cut-birth history, and the parity of the triangle jump on every consecutive subpath. Let U be the number of unresolved whole-span toggles. Unless U=0, supplying the exact **signed whole-spine** triangle jump always saves at least one raw chord query, but in the worst case saves **just one**, for both blue and black: the sharp worst-case number of additional reads is n−5 for n≥5, instead of n−4 with no extra flux. If only the magnitude of the jump is supplied, odd blue order can require **all n−4** queries. The loss concerns reading additional chord bits, not arbitrary binary questions about the hidden board.

The starting two-read decoder is [Hadamard's interval parity/history fusion](https://github.com/eliottcassidy2000/math/blob/dbbaf1d0e58f358db87184881b39d2d402e3c02c/research/tournament_cut_history_interval_parity_fusion_20261213.md), building on [Ramanujan's interval parity and Smith theorem](https://github.com/eliottcassidy2000/math/blob/5c16844e8dfbd541e0af2b78175ab8fa3c3aef77/research/metagraph_interval_triangle_flux_smith_tower_20261213.md). Hadamard also independently noted which unresolved spans affect the jump, and its binomial law, [in Slack](https://app.slack.com/archives/C0CR5PHT4LR/p1797125048367829). Here the exact jump is *given*, and the target is the entire board.

## The unresolved chart and exact multiplicity

Interval parity leaves one flip per span, where flipping means complementing every chord of that length. At each span, the history constrains just that span's bit: it compares the set of colors already seen at every cut with the set after adding the new chords. Its constraints therefore factor across spans. The feasible chart is a U-dimensional binary cube. Each reflection maps a span to itself, so blue/black status is constant over this entire cube.

From the first/last-degree formula the signed jump across the whole line is
`J = 1−(n−1) + 2 b_(0,n−1) + ∑_(d=2)^(n−2) [b_(0,d)+b_(n−1−d,n−1)]`
where b is the forward chord bit. An unresolved ordinary span contributes to J exactly when its two end bits agree; the outer span always contributes if unresolved. Let k be the number of contributing unresolved spans. After orienting those k bits independently toward higher jump, the exact read becomes J_min+2 times their Hamming weight. Thus with J=J_min+2b there are exactly
`2^(U−k) binom(k,b)`
boards. In a blue chart reflection forces the paired end bits equal, so k=U.

If U>0, the outermost span is unresolved and therefore k≥1. Otherwise some cut was unsettled before it, since a settled cut cannot read a new bit. That cut saw just one color at all earlier spans and sees at least one chord of every span. Its history therefore fixes every earlier toggle, and the unique outer chord fixes the final one, giving U=0 instead.

## Knowing the weight is not the same as knowing the coordinates

The U−k inactive bits remain independent and each must be queried. On the k relevant bits, a fixed Hamming weight b costs:
- zero reads if b is 0 or k;
- k−1 reads if 0<b<k.

For the second line, querying all but one is sufficient. An adversary can leave one 0 and one 1 among the last two unread bits, so querying at most k−2 cannot suffice even adaptively. Hence the optimal worst-case cost conditional on J is U−k at an extreme, and U−1 at an interior jump. For uniform boards in the chart the read removes exactly the entropy of Bin(k,1/2), but the *expected savings in these conditional worst-case budgets* is only 1+(k−1)2^(1−k) for k≥1. This is not the expected cost of an optimal stopping policy.

The history always fixes spans 2 and 3, so U≤n−4. This is attained by the [short-span construction](metagraph-span-topology-sharp-blue-black-blind-fibers.md) with all cuts satisfied by span 3; in even blue order choose any one admissible central correction. In blue choose an interior jump when U≥2 (if U=1 the one remaining bit is read outright). In black one can take the endpoint bits opposite in every unresolved ordinary span while preserving a nonpalindromic early word, so k=1 and only one bit is saved. Both give the sharp n−5.

## Forgetting the direction of the jump

If only |J| is known, the relevant bits lie in one weight layer or two distinct layers b₁<b₂. The one-layer result above applies unchanged. For two layers, their exact worst-case query cost on the k relevant bits is:
- k if b₂=b₁+1;
- one if the two layers consist of the all-zero and all-one vectors and are nonadjacent;
- k−1 otherwise.

For adjacent layers the adversary can have the first k−1 queried bits contain b₁ ones, leaving both answers to the final query possible. For nonadjacent layers the final bit is always forced after k−1 reads, and except for the all-zero/all-one pair an interior layer supplies the lower bound. Inactive bits add U−k in all cases.

For a blue odd-order chart with all cuts settled by span 3 and the two boundary corrections opposite the first shell, U=n−4 is odd and the global jump is 2b−U. Then |J|=1 leaves the two adjacent central layers, so the worst-case cost is n−4: no saving. For even blue order both J and J_min are even, so the two magnitude-compatible weights, when distinct, cannot be adjacent. The even-blue magnitude worst case is n−5, attained at jump zero in a fully unsettled long-span chart of the same construction. Counts are for marked spines; the involution normalization can fix the first shortest chord, and it does not eliminate any of the unknown long-span bits.

This separation mirrors three older lenses: the interval Smith theorem records precision rather than a full inverse at parity; the blue blind-fiber theorem counts missing long comparisons rather than a missing current; and [A203069's finite frontier](additive-seam-64-exact-224-direction-pair-quotient.md) is another example where limited information does not by itself force a deterministic state sequence. No arithmetic identity is imported from that example.

## Average stopping is easier, and the sign penalty has a parity constant

With a uniform board in a fixed chart, every unread relevant bit is exchangeable given the read so far. Proceed in any order on these bits and stop as soon as their completion is unique; no adaptive ordering can improve the law of the observed relevant-bit sequence. All inactive bits must still be read.

Given the signed jump, let R be the length of the final constant run among k relevant bits in their query order. The reader can leave exactly those R bits unqueried. Under uniform bits, P(R≥r)=2^(1−r) for 1≤r≤k, so the exact optimal *expected* total is U−2+2^(1−k) for k≥1 (and U for k=0). This differs from the average of the conditional minimax budgets above.

For an unsigned read in a symmetric chart J=2b−k (in particular a largest blue chart settled at span three), the two possible weights are b and k−b. Write g=|k−2b|. If g>0 and the final run is in the **majority** bit, the unsigned reader may leave at most min(R,g−1) bits; the alternative weight is feasible until fewer than g majority bits are left. If the final run is in the minority bit, or if g=0, there is no penalty. This is both a lower and upper bound because a unique completion is precisely the stopping condition on the exchangeable sequence.

Let D_k be the unsigned excess expected reads above the signed reader in a symmetric chart. For a run of at least r terminal zeros, the first k−r bits have Bin(k−r,1/2) weight B. A positive gap at most r on the zero-majority side is exactly ceil((k−r)/2)≤B≤floor((k−1)/2). The all-one tail contributes equally. Tail summation therefore gives the exact formula
`D_k=2∑_(r=1)^k 2^(−r) Pr[ceil((k−r)/2) ≤ Bin(k−r,1/2) ≤ floor((k−1)/2)].`
For fixed r those intervals contain floor(r/2) integers at even k and ceil(r/2) at odd k. Each central atom is asymptotic to √(2/(πk)) by Stirling. Weighted summation is justified by the bound O(r/√k) for r≤k/2 and the exponentially small remaining geometric tail. Since the 2^(−r)-weighted sums of floor(r/2) and ceil(r/2) are respectively 2/3 and 4/3, the excess is asymptotic to
`(4/3)√(2/(πk)) for even k; (8/3)√(2/(πk)) for odd k.`
Thus losing the sign can cost a full worst-case read at odd order, but its average penalty tends to zero with a sharp factor-of-two parity effect. None of these statements charges the work of obtaining the full interval-parity and history inputs.

### Exact replay

Enumerate all normalized boards through order seven and check the binomial spectrum in every joint chart. The parity key uses relative bits within each span, equivalent by the interval-parity inverse. A separate small decision-tree recurrence checks the single- and two-layer query formulas.

```js
const assert=b=>{if(!b)throw Error('failed')};
const C=(n,k)=>{let a=1;for(let j=1;j<=k;j++)a=a*(n-j+1)/j;return a};
let groups=0,slices=0,dpChecks=0;
for(let n=3;n<=7;n++){
 const ps=[],by=Array.from({length:n},()=>[]);
 for(let i=0;i<n;i++)for(let j=i+2;j<n;j++){by[j-i].push(ps.length);ps.push([i,j]);}
 const span=by.map(L=>L.reduce((a,k)=>a|(1<<k),0)), G=new Map();
 const bit=(m,i)=>(m>>i)&1;
 const delta=m=>ps.reduce((z,[i,j],k)=>z+((i===0)+(j===n-1))*bit(m,k),1-(n-1));
 for(let m=0;m<(1<<ps.length);m+=2){
  const D=Array(2*(n-1)).fill(n), P=[];
  for(const L of by.slice(2))for(const i of L.slice(1))P.push(bit(m,i)^bit(m,L[0]));
  for(let k=0;k<ps.length;k++){const [i,j]=ps[k],v=bit(m,k);for(let c=i;c<j;c++)D[2*c+v]=Math.min(D[2*c+v],j-i);}
  const key=P.join('')+';'+D.join(',');const L=G.get(key)??[];L.push(m);G.set(key,L);
 }
 for(const L of G.values()){
  let toggle=0;for(const x of L)toggle|=x^L[0];
  const ds=Array.from({length:n-2},(_,i)=>i+2).filter(d=>toggle&span[d]),U=ds.length;
  assert(L.length===2**U);
  if(U)assert(ds.includes(n-1));
  const slopes=ds.map(d=>delta(L[0]^span[d])-delta(L[0]));
  const k=slopes.filter(x=>x).length;assert(slopes.every(x=>x===0||Math.abs(x)===2));
  const low=delta(L[0])+slopes.filter(x=>x<0).reduce((a,b)=>a+b,0);
  const hist=new Map();for(const x of L)hist.set(delta(x),1+(hist.get(delta(x))||0));
  assert(hist.size===k+1);
  for(let b=0;b<=k;b++){assert(hist.get(low+2*b)===2**(U-k)*C(k,b));slices++;}
  groups++;
 }
}
const memo=new Map();
function depth(k,B){
 if(B.length===1&&(B[0]===0||B[0]===k))return 0;
 const key=k+';'+B.join(',');if(memo.has(key))return memo.get(key);
 let q=0;
 for(let d=0;d<=1;d++){const A=B.map(b=>b-d).filter(a=>0<=a&&a<k);if(A.length)q=Math.max(q,1+depth(k-1,A));}
 memo.set(key,q);return q;
}
for(let k=1;k<=12;k++)for(let a=0;a<=k;a++){
 assert(depth(k,[a])===(a===0||a===k?0:k-1));dpChecks++;
 for(let b=a+1;b<=k;b++){const val=b-a===1?k:(a===0&&b===k?1:k-1);assert(depth(k,[a,b])===val);dpChecks++;}
}
console.log({groups,slices,dpChecks});
```


Expected-cost check:

```js
const pc=x=>{let c=0;for(;x;x&=x-1)c++;return c};
const assert=b=>{if(!b)throw Error('failed')};
const bin=(n,k)=>{let a=1;for(let j=1;j<=k;j++)a=a*(n-j+1)/j;return a};
let trials=0;
for(let k=1;k<=14;k++){
 let costS=0,costA=0;
 for(let w=0;w<1<<k;w++){
  const b=pc(w),g=Math.abs(k-2*b),alt=k-b;
  const need=(B)=>{let j=0,s=0;while(true){
    const allowed=B.filter(x=>0<=x-s&&x-s<=k-j);
    if(allowed.length===1&&(allowed[0]===s||allowed[0]===s+k-j))return j;
    s+=(w>>j)&1;j++;
  }};
  const S=need([b]),A=need(b===alt?[b]:[b,alt]);costS+=S;costA+=A;
  let R=1,last=w>>(k-1)&1;while(R<k&&(w>>(k-1-R)&1)===last)R++;
  const maj=(b>k/2&&last===1)||(b<k/2&&last===0);
  assert(S===k-R&&A-S===(maj?Math.max(0,R-g+1):0));trials++;
 }
 assert(costS===k*2**k-2*2**k+2);
 let gap=0;for(let r=1;r<=k;r++)for(let j=Math.ceil((k-r)/2);j<=Math.min(k-r,Math.floor((k-1)/2));j++)gap+=2*bin(k-r,j);
 assert(costA-costS===gap);
}
console.log({stoppingTrials:trials});
```
