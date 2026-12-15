# One common prefix bank for every mark at every deadline

This extends [Kaczynski's weighted rank polygon](https://github.com/eliottcassidy2000/math/blob/0d1974a80a5171248cb661664098b49570e204a5/research/ulam-optimal-common-prefix-entropy-rank-polygon.md), where one fixed weighting has one optimal nested bank. Here the entire vector of service requirements can change from deadline to deadline. There is an exact finite-replica criterion, even compared with nonlinear and randomized reports.

Let v_i be linear forms on a vector space over F_q, restricted if desired to the translation space of a supplied affine equalizer fiber. Sample n independent uniforms; A_i is the n-replica vector of the i-th output. Ignore deterministic marks. In base-q entropy units, require the common report by deadline h to have cost at most the nondecreasing integer b_h, and require I(A_i;B_h)≥a_hi, where a_hi are nondecreasing in h for each i and integer in [0,n]. Reports at successive deadlines must be prefixes of the same bank.

**The exact criterion is**
```
for every deadline h and independent set I of restricted marks:
                       Σ_(i∈I) a_hi ≤ b_h.
```
Arbitrary nonlinear or randomized reports gain nothing for these integer service vectors. For real-valued service targets obeying this criterion, one nested linear bank meets the integer budgets and misses any target by less than one q-ary information unit. If requirements are not already monotone, take the coordinatewise running maximum before testing: information in a true prefix never decreases.

## Proof

For necessity, the joint output of an independent set of marks is a product of uniform replica outputs. Their individual mutual informations sum to at most the mutual information of the joint output, which is at most the report entropy. This is true for any report. For sufficiency, for replica j=1,…,n take the proposed subspace at deadline h to be
```
U_(h,j) = span{v_i : a_hi ≥ j}.
```
These subspaces are increasing with h for each j. A single basis of the replica's dual space can be adapted to all of them: extend the previous basis at each step. On the direct sum of replicas, reveal the new vectors of all these basis extensions in deadline order. The required number of revealed digits by deadline h is Σ_j rank{v_i:a_hi≥j}. For integer a, the matroid greedy theorem identifies this sum exactly with max independent I Σ_(i∈I)a_hi. One way to see this is to sort marks by decreasing a and greedily add independent ones. At each threshold the selected marks form a basis of the threshold span, so summing its size counts each selected mark exactly a_hi times. Thus the candidate prefix uses at most b_h digits. If a physical prefix must use the whole budget, expose further digits in the same increasing basis order, which only increases recoverable information. Work up to the total available dimension (never spend unused budget on extra reports).

For every i, on each of the first a_hi replicas its marked digit is a linear combination of the exposed basis directions. Therefore its information across n replicas is at least a_hi. If a_hi are real, use floor(a_hi) instead: the criterion is preserved with no entropy slack, and the loss is less than one unit at each coordinate and deadline. This proof gives one compatible bank *for the given trajectory*, not a universal bank that could satisfy two incompatible first-deadline choices made later.

## Source boundary

On the [divided seam graph](https://github.com/eliottcassidy2000/absolute-shtuka/blob/884062885a1245409370b25ff60eef329bd0c8b0/sources/project11-divided-seam-as-marked-preimage.md), fixing the joint integral graph and then a nonempty affine fiber makes this test available on its kernel. The bank depends only on the linear restrictions, not the chosen translate. It does not replace a source witness by an entropy count, or identify the joint frame or the distribution in the released proof. The also-open crossed-subsets problem assigns separate digit subsets to each mark; it is not the common-prefix service model treated here.

Replay: 8,000 finite multideadline checks on random binary represented matroids and rational monotone request vectors, comparing exact revealed subspace ranks and attained replica counts against the unrounded budgets.
```js
const add=(B,x)=>{for(let b of B)x=Math.min(x,x^b);if(!x)return false;B.push(x);B.sort((a,b)=>b-a);return true;};
const rank=A=>{let B=[];A.forEach(x=>add(B,x));return B.length;};
let seed=9387;
function rnd(m){seed=(Math.imul(1664525,seed)+1013904223)>>>0;return Math.floor(seed/2**32*m);}
let checks=0;
for(let z=0;z<1000;z++){
 const m=7,n=2+rnd(9),v=Array.from({length:m},()=>1+rnd(15)),B=Array.from({length:n},()=>[]),score=Array(m).fill(0),Q=37;
 for(let h=0;h<8;h++){
  for(let i=0;i<m;i++)score[i]=Math.min(Q,score[i]+rnd(9));
  let realQ=0;for(let u=1;u<=Q;u++)realQ+=rank(v.filter((_,i)=>score[i]>=u));
  for(let j=1;j<=n;j++)v.filter((_,i)=>n*score[i]>=j*Q).forEach(w=>add(B[j-1],w));
  if(B.reduce((s,E)=>s+E.length,0)*Q>n*realQ)throw Error('budget');
  for(let i=0;i<m;i++)if(B.filter(E=>!add([...E],v[i])).length<Math.floor(n*score[i]/Q))throw Error('service');
  checks++;
 }
}
console.log(checks);
```
