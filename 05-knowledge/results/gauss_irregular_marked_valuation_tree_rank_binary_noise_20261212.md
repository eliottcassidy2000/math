# Irregular marked-tree search: an exact rank and a binary noise law

[Euclid's highest-valuation tie-break](https://github.com/eliottcassidy2000/math/commit/6349541f4042f1a0adc83bcaa0552c269da34232) and Euler's joint charge suggest replacing the ambient prime-power alphabet by the actual marked tree. The natural parameter is a bottom-up rank that knows when several leaves are already the same answer.

## Model and theorem

A finite rooted tree has arbitrary degrees and leaf depths. Every leaf carries a label, possibly repeated in other branches. A query names a leaf \(q\); its honest reply is the depth of \(\operatorname{lca}(q,x)\) for the hidden leaf \(x\). The objective is the label of \(x\), not necessarily \(x\). Let \(C_k\) be the worst-case optimal adaptive cost with \(k\) false reports, and \(\Delta\) the maximum branching degree. Flagged erasures are free of information but cost a probe.

Compute \(D\) recursively. A subtree whose leaves have just one label has rank zero. At a nonconstant node with \(b\) children, sort the \(r\) positive child ranks \(d_1\ge\cdots\ge d_r>0\). The remaining children are monochromatic; let \(m\) be the largest multiplicity of a single label among these, with \(m=0\) if there are none. Then
\[
D=\max\bigl\{b-m,\ \max_{1\le i\le r}(i-1+d_i)\bigr\}.
\]
For a nonconstant tree \(C_0=D\), and in general
\[
D+2k\ \le C_k\ \le D+\Delta k.
\]
With \(s\) allowed flagged erasures, add \(s\) to both bounds. In particular **every binary tree with arbitrary repeated labels has the exact law \(D+2k+s\)**. The constant-label case costs zero.

For example, if the three children at a node have ranks \(4,2,0\), the node rank is 4, not \(4+2\). A binary comb can have arbitrarily many distinct leaf labels and physical depth, yet rank 1: the query at its longest spine leaf gives a distinct LCA depth for each tooth. The exact noisy cost for this comb and for any relabelling that still has two labels is \(2k+1\).

## Why the rank is exact without noise

Along the transcript that answers “miss this child” at the root, a probe eliminates exactly its chosen child. A probe outside current candidates gives constant information. If the \(i\)-th child inspected is nonconstant, an adversary inside it obtained no earlier in-child probe and can force that child's own rank in additional reads (including that probe). This gives the lower bound \(i-1+d_i\) in the actual inspection order. Sorting nonconstant children first by decreasing rank can only decrease the maximum of these lower bounds. To finish on root misses alone, the children left must be homogeneous with a common label and there are at most \(m\) of them. If there are none, the last child requires one or more internal reads anyway. This gives \(b-m\). For the matching strategy use that sorted order, leaving a largest monochromatic block for last. The probe that hits a nonconstant child is also the first probe of an optimal local strategy, not an extra membership probe.

## The noisy proof

At each node use the same child order: positive ranks decreasing, then the pure children not in the saved block, then the saved block. Order individual leaves lexicographically by these tree orders. Run the maximum remaining-allowance decoder with this tie-break, stopping when all live leaves share a label.

Fix final live leaves \(A,B\) of distinct labels, and take \(W\) to be the earlier one in this priority order. A *fringe* is an off-path child along the pair's common path, or an off-pair child at their split. A common-honest query in a fringe lowers every allowance there relative to \(W\) by one. If a fringe is ordered after \(W\), even its first query needs an earlier recharge from a report false for \(W\); otherwise one initial probe is free. For a pair sharing child \(i\), that node contributes \(i-1\) free fringes. At the split, the earlier child of a different-label pair cannot be in the saved block (two children in it have the same label), so there are at most \(b-m-1\) free fringes. The recurrence gives at most \(D-1\) free fringes in total.

An answer's consistency set is one prefix annulus (all but one child of a node) or one leaf. If false for both finalists it can recharge at most \(\Delta-1\) fringes; if true for the other finalist but false for \(W\) it can recharge at most \(\Delta-2\). Indeed, an annulus above the split either contains the shared child and both finalists, or excludes that child; at the split, a consistency set containing exactly the other finalist can include only the off-pair children. Below the split it cannot meet a fringe if it contains the other finalist. An annulus located off the common-and-split structure lies in a single fringe and cannot include either finalist.

Write \(b_0\) for reports false for both, \(n_W,n_*\) for reports false only for the indicated finalist. Counting the reports themselves as well as their possible recharges, an ambiguous transcript has length at most
\[
D-1+\Delta b_0+(\Delta-1)n_W+n_*
\le D-1+\Delta k.
\]
No assumption is needed that \(W\) has fewer exclusive lies: \(b_0+n_W\le k\) and \(b_0+n_*\le k\) hold separately. In fact the same argument replaces \(\Delta\), for any particular pair, by the maximum branching degree on its common path through the split, since any off-path annulus lives in at most one fringe. This can improve the general upper bound when the deepest distinguishing pairs never visit a high-degree node.

For the lower bound, the adversary can answer honestly for the first \(D-1\) queries while retaining a pair of different labels (otherwise that strategy would beat the exact noiseless rank). Fix such a pair. Over the next \(2k\) probes answer honestly for both whenever possible, and alternate charging them on queries that separate them. Both remain feasible, each with at most \(k\) lies. This gives \(D+2k\) for every branching degree. Erasures can be front-loaded in the lower bound and retried in the upper.

## Exact minimax checks

The replay permits all centers, including those already excluded, and all depth replies under noise. Seeded irregular examples give 879 nonconstant settings and 42,717 memoized states, including 573 binary settings with equality. Pure-label controls are included but not counted.

```js
function trial(words,labels,k){
 const n=words.length,H=Math.max(...words.map(x=>x.length));
 function rank(I,t){
   if(new Set(I.map(i=>labels[i])).size<=1)return [0,0];
   const G=new Map();for(const i of I){const d=words[i][t];if(!G.has(d))G.set(d,[]);G.get(d).push(i)}
   const dr=[],pure=new Map();let delta=G.size;
   for(const J of G.values()){
     const [r,b]=rank(J,t+1);delta=Math.max(delta,b);
     if(r)dr.push(r);else pure.set(labels[J[0]],1+(pure.get(labels[J[0]])??0));
   }
   dr.sort((a,b)=>b-a);
   return [Math.max(G.size-Math.max(0,...pure.values()),...dr.map((r,i)=>r+i)),delta];
 }
 const [D,delta]=rank(words.map((_,i)=>i),0);
 const read=words.map(x=>words.map(y=>{let j=0;while(x[j]!==undefined&&x[j]===y[j])j++;return j}));
 const memo=new Map();
 function min(s){
   if(new Set(s.flatMap((l,i)=>l<0?[]:[labels[i]])).size<2)return 0;
   const key=s.join(',');if(memo.has(key))return memo.get(key);
   let best=Infinity;
   for(let q=0;q<n;q++){
     let c=0;
     for(let r=0;r<=H;r++){
       const b=s.map((a,i)=>Math.max(-1,a-(read[q][i]!==r)));
       if(b.join(',')===key){c=Infinity;break}
       c=Math.max(c,1+min(b));
     }
     best=Math.min(best,c);
   }
   memo.set(key,best);return best;
 }
 const C=min(words.map(()=>k));return [D,delta,C,memo.size];
}
function replay(){
 let state=15162324,states=0,tested=0,bin=0;
 const roll=n=>((state=Math.imul(1664525,state)+1013904223>>>0)>>>9)%n;
 for(let z=0;z<360;z++){
   const b=2+z%2;
   let words=[''];
   for(let i=0;i<2+roll(4);i++){
     const j=roll(words.length),x=words[j],s=2+roll(b-1);
     words.splice(j,1,...Array.from({length:s},(_,l)=>x+l));
   }
   const colors=2+roll(4),labels=words.map(()=>roll(colors));
   for(let k=0;k<=1+(b===2);k++){
     const [D,d,C,n]=trial(words,labels,k);if(!D){if(C)throw Error('constant');continue}
     if(C<D+2*k || C>D+d*k)throw Error(JSON.stringify({words,labels,k,D,d,C}));
     states+=n;tested++;if(d===2)bin++;
   }
 }
 return {states,tested,bin};
}
console.log(replay());
```
