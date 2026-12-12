# A 92-probe physical two-lie decoder for 78 phase bits

On the reflected-digit CRT family, one raw triple count implements each [subcube test](hadamard_crt_independent_phase_noisy_subcube_banks_20261212.md). With 78 bits and two lies, the existing [physical lower bound](https://github.com/eliottcassidy2000/math/commit/59a95d97d3ef7652087fe45e80dcc7732bf6b084) is 91 and [Riemann's star decoder](https://github.com/eliottcassidy2000/math/commit/4f906b6871dd7572110aa84c40e7fc44c216f887) used at most 93. The new upper bound is **92**. Subsequently, [Hadamard’s paired-star decoder](https://github.com/eliottcassidy2000/math/commit/4c7e6aad8331c1e9f74f578903206199763d4961) reused the alphabetic tree below, absorbed verification into the finish, and attained the exact optimum 91. This note records the separate-verification construction and its general interval bound.

More generally let m≥6, b=2^(m−1), and b≤r≤5b/4−1. After reading the r bits once, the second stage takes at most 2m additional probes. Use ordinary prefix comparisons, but **put the deep leaves where their later repair is cheaper**. As in [classical ordered search](https://people.csail.mit.edu/rivest/pubs/RMSKW80.pdf), queries compare an unknown index to a threshold. Unlike protected ordered search, this phase intentionally allows a wrong proposal and handles it in a later subcube state.

## The alphabetic tree

Number the first-disagreement candidates 0,…,r−1 and put the no-disagreement sentinel at r. Start with the full tree of depth m−1, having b leaves in order. Split just its last r+1−b leaves into two. Assign the r+1 candidates to the new leaves in order. A threshold query is the conjunction saying every coordinate before the right child's first index equals its recorded value. After reaching a nonsentinel i, ask once whether bit i actually disagrees.

Use the same star reduction as Riemann. A sentinel leaves the original tentative word as center with up to two lies, and only clean singleton deviations. A rejected proposal leaves that same center with at most one lie and only clean singleton deviations. An accepted proposal flips i, leaves that new center with at most one lie, and all alternatives are clean neighbors. These allowance bounds follow by charging one initial lie per true deviation, plus every comparison and verification that differs from a candidate's truthful answer. In particular two-deviation candidates cannot lie during the search or verification.

A star with center allowance k and N honest neighbors is decodable in t probes when N+Σ_(j=0)^k binom(t,j)≤2^t, by [the physical star splitting recurrence](https://github.com/eliottcassidy2000/math/commit/4f906b6871dd7572110aa84c40e7fc44c216f887). Center-containing conjunctions can include any subset of its current neighbors.

## Why a deep proposal is cheap

- **Accept:** clean two-deviation candidates have i as their first true deviation. Their other deviation is later than i, giving at most r−1−i such neighbors. The original tentative word can add at most one more. Thus N≤r−i.
- **Reject:** a clean one-deviation candidate at j≠i must differ in exactly one search comparison from the recorded path; j=i may also survive, by a false rejection. Every deep leaf lies in the last quarter of the *original* b leaves, since the split suffix has length at most b/4. Its first two search replies therefore went right. Any j<b/2 would disagree with both replies, so is eliminated. Thus N≤r−b/2, including j=i.

Both counts are at most b−m: for acceptance, i≥3b/4, and for rejection r−b/2≤3b/4−1, while b/4≥m. Hence either star fits in m−1 queries since its available honest-neighbor capacity is 2^(m−1)−(1+(m−1))=b−m. A deep nonsentinel costs m+1+(m−1)=2m total. A shallow nonsentinel costs at most (m−1)+1+m. A sentinel has at most r neighbors and up to two lies, so its final star fits in m, since r+1+m+binom(m,2)≤2b. The inequalities follow from m≥6 and r≤5b/4−1.

At r=78 use m=7, b=64: split the last 15 original leaves. The exact largest deep stars have 17 clean neighbors on rejection and 28 on acceptance, versus the capacity 57. Some shallow outcomes still need the full budget of 14 post-scan probes in this construction.

## Exact replay

Enumerate all post-scan states with zero, one, or two deviations from the recorded word (translate the recorded bits to zero), and every search leaf/verification answer. Count disagreements with the true comparisons, including the initial deviations. At r=78 this gives 483,874 exact membership checks. The inequalities above, not a balanced tree with dummy impossible leaves, are what save the probe.

```js
function verify(r){
 const m=Math.ceil(Math.log2(r+1)), b=2**(m-1), e=r+1-b;
 const leaves=Array.from({length:b},(_,i)=>{
  const w=i.toString(2).padStart(m-1,"0");
  return i<b-e?[w]:[w+"0",w+"1"];
 }).flat();
 const first=new Map();
 for(let j=0;j<leaves.length;j++)for(let t=0;t<=leaves[j].length;t++){
  const p=leaves[j].slice(0,t);
  if(!first.has(p))first.set(p,j);
 }
 let checks=0,deepNo=0,deepYes=0,worst=0;
 const cands=[[]];
 for(let i=0;i<r;i++){
  cands.push([i]);for(let j=i+1;j<r;j++)cands.push([i,j]);
 }
 for(let i=0;i<=r;i++){
  const word=leaves[i], pivots=[...word].map((_,t)=>first.get(word.slice(0,t)+"1"));
  for(const accepted of (i===r?[false]:[false,true])){
   const center=accepted?[i]:[], remaining=2*m-word.length-(i<r?1:0);
   let centerAllowance=-1, neighbors=0;
   for(const x of cands){
    const least=x[0]??r;
    let spent=x.length+pivots.reduce((k,p,t)=>k+(+(least>=p)!==+word[t]),0);
    if(i<r) spent+=(accepted!==x.includes(i));
    checks++;if(spent>2)continue;
    const diff=x.filter(j=>!center.includes(j)).length+center.filter(j=>!x.includes(j)).length;
    if(diff===0)centerAllowance=2-spent;
    else if(diff===1&&spent===2)neighbors++;
    else throw Error(JSON.stringify({r,i,accepted,x,spent}));
   }
   const volume=(t)=>neighbors+(centerAllowance<0?0:1+(centerAllowance>=1?t:0)+(centerAllowance>=2?t*(t-1)/2:0));
   if(volume(remaining)>2**remaining)throw Error("too heavy");
   let t=0;while(volume(t)>2**t)t++;
   worst=Math.max(worst,word.length+(i<r?1:0)+t);
   if(word.length===m&&i<r){
    if(accepted)deepYes=Math.max(deepYes,neighbors);else deepNo=Math.max(deepNo,neighbors);
   }
  }
 }
 return {r,checks,deepNo,deepYes,total:r+worst};
}
console.log(verify(78));
console.log([32,35,39,64,79,128,159].map(verify));
```
