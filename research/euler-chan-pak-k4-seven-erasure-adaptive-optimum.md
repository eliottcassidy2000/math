# K4 sparse strong-border reads: exact budget through seven erasures

Use only the original 193 physical masks in [the six-read marked K4 observer](https://github.com/eliottcassidy2000/math/blob/6ff370b0285bd5bd3bfaabbe3f354adf4620346f/research/euler-k4-strong-border-six-adaptive-reads.md). For s=0,1,…,7 announced erasures the exact adaptive budget is **6+s**. A physical mask is never reread. This extends the one-erasure benchmark in [Hadamard's fixed/adaptive comparison](https://github.com/eliottcassidy2000/math/blob/5d4464b264715666c11ee509b1063e5300a5cf90/research/hadamard-chan-pak-k4-ten-fixed-one-erasure.md) and uses the same state principle as the [larger K5 result](https://github.com/eliottcassidy2000/math/blob/d2d244ad6bbef7f88262d258810d8475bbb89b07/research/shannon-chan-pak-k5-strong-border-three-erasure-optimum.md).

For the lower bound an adversary erases the first s queries, leaving six binary successes necessary to distinguish 64 cores. For the upper bound, search an exact decision tree with state (X,s,L), where X is the set of surviving cores, s the number of erasures still allowed, and L the erased *physical* masks that are still nonconstant on X. Discard all previously answered masks from memory: they are constant on X forever and therefore are never chosen again. Erased masks also become irrelevant when constant. A query is accepted only if both ordinary branches are solvable AND (if admissible) the erasure branch is solvable. On ordinary branches track only erased masks that still split.

The following replay appends to the linked six-read code (which builds A mapping physical masks to exact response columns). No merging of equal truth columns is allowed, since distinct physical masks are separate probes when one is erased. The deterministic memoized search checks seven erasures in 41,495 new states.

```js
const C=[...A], full=(1n<<64n)-1n;
const wt=x=>x.toString(2).replace(/0/g,"").length;
const wanted=[63,326,1063,2775,6275,12668,23631,41495];
for(let erasures=0;erasures<=7;erasures++){
 const memo=new Map(); let nodes=0;
 const filter=(L,X)=>L.filter(t=>{const w=X&C[t][1];return w&&w!==X;});
 function go(X,s,L,b){
  if(!(X&(X-1n)))return true;
  if(b===0||wt(X)>2**(b-s))return false;
  const k=X.toString(36)+","+s+","+L.join(".");
  if(memo.has(k))return memo.get(k);
  nodes++;
  const Q=[];
  for(let i=0;i<C.length;i++){
   if(L.includes(i))continue;
   const V=X&C[i][1];if(!V||V===X)continue;
   const t=wt(V),m=Math.max(t,wt(X)-t);
   if(m<=2**(b-s-1))Q.push([m,i,V]);
  }
  Q.sort((a,b)=>a[0]-b[0]);
  for(const [m,i,V] of Q){
   const Y=X^V;
   if(!go(V,s,filter(L,V),b-1)||!go(Y,s,filter(L,Y),b-1))continue;
   if(s&&!go(X,s-1,[...L,i].sort((a,b)=>a-b),b-1))continue;
   memo.set(k,true);return true;
  }
  memo.set(k,false);return false;
 }
 if(!go(full,erasures,[],6+erasures)||nodes!==wanted[erasures])throw Error([erasures,nodes]);
}
```

These are exact announced-erasure budgets in a specified finite physical bank. They say nothing about unannounced wrong bits, relative matrix rank error, or Chan–Pak existence.
