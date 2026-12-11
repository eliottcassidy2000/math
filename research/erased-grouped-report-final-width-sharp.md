# When to reread an erased grouped report

[The pair-prefix erasure criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1797018366605669) extends to arbitrary grouped prefixes if the final query may repeat an erased report. It cannot always be narrowed to a pair. Here labels are modulo global left multiplication in a nontrivial group. A report gives the complete local orbit on a named support. There are \(t\ge1\) lies and \(s\ge1\) flagged erasures anywhere, including the final query.

## Exact threshold, and the width actually needed

For any fixed prefix bank let its minimum cut \(\lambda\) be the least number of report supports crossing a nontrivial two-part coordinate cut, with multiplicity. If the last query can repeat any prefix support, a fixed prefix followed by at most one adaptive query works **if and only if** \(\lambda\ge D=2t+s\).

For necessity, shift all labels on one side of a deficient cut by a fixed nonidentity element. The two honest prefixes differ on exactly its crossing reports. Erase up to \(s\) of those and divide the remaining disagreements, at most \(2t-1\), between the two possible truths. Both explanations survive and one has a lie left. That explanation can impersonate the other's final reply regardless of the chosen support.

For sufficiency, two distinct candidates disagree on at least \(D\) honest prefix reports: group the coordinates by their relative gauge and take one class against the rest. If there are fewer than \(s\) erasures, two candidates could explain at most \(2t+s-1\) disagreements, impossible. Otherwise, for **any pair** of surviving candidates, all \(s\) erased reports belong to their disagreement set and each candidate has exhausted its \(t\) lies. Thus **every erased support is injective on the entire candidate list**. Repeat any erased support now; no fault budget remains. This proof both permits the final query to be erasable in the model and explains why the adversary cannot erase one when it is needed.

The last query can therefore have width at most the smallest erased support. If fewer than \(s\) prefix reports exceed a specified width \(w\), a final width-\(w\) query always suffices. In particular for pair-only prefixes no separate three-way cut test is needed when \(s>0\). Mixed prefixes retain the same guarantee when at most \(s-1\) reports are larger than pairs. This is a sufficient condition for a narrow final query, not a necessary one.

## Every final width can be forced on a minimum-cut bank

Take \(r\ge3\) labels arranged on a cycle. Use \(t\) copies of each consecutive pair in the fixed prefix and \(s\) copies of the complete \(r\)-label report. Its minimum cut is exactly \(2t+s\). Erase all full reports. On the oriented cycle set all displayed ratios to \(1\) except the final closing edge, where they are some \(g\ne1\). Each candidate can correct exactly one edge, spending its \(t\) lies by correcting that entire bundle. These are the only candidates because the displayed cycle product is \(g\), and changing any one edge to make the product \(1\) determines its new value and the global orbit uniquely.

In the gauge where vertex 0 is \(1\), correcting the closing edge gives the constant string. Correcting the edge from \(j\) to \(j+1\) instead gives \(1\) up to \(j\) and \(g^{-1}\) thereafter. If a final support omits vertex \(v\ne0\), the two repairs on its incident edges agree everywhere that remains. If it omits vertex 0, the repairs on the two edges at 0 agree on the other coordinates after a gauge shift. **Every proper subset fails** as a last query on this transcript. Hence the erased-report width bound is sharp for all \(r,t,s\), and there is no blanket pair criterion for hypergraph prefixes just from their minimum cuts.

## Archive mechanisms

- The [runner contact holonomy packet](https://github.com/eliottcassidy2000/math/commit/bb65aee2faa2981eff227e4369f8ab637ac33c82) suggests keeping the cycle discrepancy even when the local edge charts each look valid.
- The [relative Bockstein packet](https://github.com/eliottcassidy2000/math/commit/3e57ebb2466588ec8f06a9e98f1a00e834bccf03) motivates a joint defect test when separate comparisons pass. The erased full report is the joint separating object here, not any one of its pair projections.
- The [arithmetic-seam remainder](../05-knowledge/results/arithmetic_seams_20260921_operations.md) motivates retaining the address of what was lost. An erasure flag records an entire support, and that support becomes the exact decoder once all budgets are tight.

This is a prescribed-bank theorem, not a claim that optimal freely designed grouped banks require large final reads: the [twin-class construction](../05-knowledge/results/heraclitus_grouped_multiple_lies_final_pair_with_prefix_erasures_20261211.md) is precisely a way to avoid that burden. The construction above isolates the limitation of the cut test alone when the final query is restricted in width.

```js
(()=>{
 const ok=x=>{if(!x)throw Error('certificate failed');};
 const G=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
 const ix=x=>G.findIndex(y=>y.join()===x.join());
 const inv=G.map(a=>ix([0,1,2].map(j=>a.indexOf(j))));
 const ratio=G.map(a=>G.map(b=>ix(b.map(j=>a.indexOf(j)))));
 let cuts=0,omissions=0,words=0;
 for(let r=3;r<=10;r++)for(let t=1;t<=4;t++)for(let s=1;s<=4;s++){
   let low=Infinity;
   for(let U=1;U<(1<<r)-1;U+=2){
     let z=0;for(let i=0;i<r;i++)z+=((U>>i)^(U>>((i+1)%r)))&1;
     low=Math.min(low,t*z+s);cuts++;
   }
   ok(low===2*t+s);
 }
 for(let r=3;r<=7;r++)for(let g=1;g<G.length;g++){
   const out=Array(r).fill(0);out[r-1]=g;
   const W=[];
   for(let j=0;j<6**(r-1);j++){
     let code=j,x=[0];for(let i=1;i<r;i++,code=Math.floor(code/6))x.push(code%6);
     let bad=0;for(let i=0;i<r;i++)bad+=ratio[x[i]][x[(i+1)%r]]!==out[i];
     if(bad<=1)W.push(x);
     words++;
   }
   ok(W.length===r);
   for(let v=0;v<r;v++){
     const L=Array.from({length:r},(_,j)=>j).filter(j=>j!==v);
     const U=new Set(W.map(x=>L.map(k=>ratio[x[L[0]]][x[k]]).join()));
     ok(U.size<r);omissions++;
   }
 }
 return {cuts,omissions,words};
})()
```
