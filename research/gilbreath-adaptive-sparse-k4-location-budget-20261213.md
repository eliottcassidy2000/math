# Adaptive sparse K4 comparisons: at most one more than detection

Combine the [archived sparse comparison-component theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/7da7f35b8d195742323272c86d77a67745dbe7a4) with the marked [four-vertex XOR read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/gilbreath-four-tournament-xor-contact.md). Assume N freely variable binary slots with at most k≥1 ones, a known-zero reference, and arbitrary noiseless pair comparisons. The goal here is localization (recover the whole tape), *not* binary detection.

Write D=N−floor(N/(k+1)). **The optimal worst-case adaptive budget is either D or D+1**. If k+1 divides N and N>0, the exact answer is D+1. In particular, for eight slots and one possible contact, detection takes four, adaptive localization five, and fixed localization six. For k=1 the general answer is floor(N/2)+1 (odd N≥3 uses groups of pairs and one triple: query pairs first, resolve a discovered contact immediately, or read two comparisons on the final triple). If N≤k, read directly against the reference with N comparisons, which matches D.

## Proof of the one-read gap

Detection lower bound D follows on the all-zero path: every unanchored graph component must contain at least k+1 slots. When N>k, split into floor(N/(k+1)) groups of size at least k+1 and query a tree per group. In each group outcomes determine the tape up to complement. Suppose two groups A and B remain ambiguous given all the answers and the global weight budget. Write their lower/higher possibilities as weights a≤a' and b≤b'. Both a'+b≤k and a+b'≤k must hold, since each high possibility can be completed only with at least the low weight in the other group. Adding implies (a+a')+(b+b')≤2k, contradicting that the two group sizes sum to at least 2k+2. Thus every group except at most one is determined and an anchored read resolves the last. This improves the fixed-bank localization bound by a linear amount in N at fixed k.

If N=(k+1)h and a purported adaptive localizer uses at most D, examine its all-zero path. It must end with h unanchored components, each of size exactly k+1, with the reference isolated and exactly D tree edges. Cut its *last* edge. On this exhausted branch's prefix, either shore of that edge inside its component can be the full support of a tape; both shores have sizes between 1 and k. The two tapes give zero on all prefix comparisons and one on the final comparison, so the last alternate branch can't distinguish them in budget D. This proves the matching lower bound in the divisible case.

## Exact compressed decision recursion in the remaining cases

For arbitrary N,k store, for each unanchored comparison component, the two possible weights (a,b), sorted, and subtract the weights of anchored components from the remaining budget. A component whose higher choice is impossible even when every other component takes its lower choice can be discarded after paying its lower weight. Terminal states have no undecided component. A comparison within an already connected component is known. An anchor query on (a,b) removes it and spends a or b. A comparison between (a,b) and (c,d) replaces both by either (a+c,b+d) or (a+d,b+c), sorting again. The branches are exhaustive, and each pair of opposite orientations is representable by choosing any marked vertex per component and swapping the two branch names if necessary. Minimize over these moves, maximize over feasible answers. Memoize the sorted multiset and remaining slack after subtracting all cheap choices. The checkpoints below regenerate exact budgets through N=18 and k≤6; they distinguish genuine additional-read cases away from divisibility (e.g. N=7,k=2) from cases where D suffices (N=8,k=2). This is an exact observation model, not a sparsity theorem for prime contacts.

```js
const memo=new Map;
function solve(K, pairs){
 if(K<0)return -Infinity;
 let C=[];
 for(let [a,b] of pairs){if(a>b)[a,b]=[b,a];K-=a;C.push([a,b]);}
 if(K<0)return -Infinity;
 C=C.filter(([a,b])=>b-a<=K).sort(([a,b],[c,d])=>a-c||b-d);
 if(!C.length)return 0;
 // Remaining K is excess above the cheap choices; reintroduce their minimum before next normalization.
 const budget=K+C.reduce((s,p)=>s+p[0],0);
 const key=K+':'+C.join(';');if(memo.has(key))return memo.get(key);
 let best=Infinity;
 for(let i=0;i<C.length;i++){
  if(i&&String(C[i])===String(C[i-1]))continue;
  // Compare to any known reference; either polarity produces the same two branch states.
  const [a,b]=C[i], U=C.filter((_,k)=>k!==i);
  best=Math.min(best,1+Math.max(solve(budget-a,U),solve(budget-b,U)));
  for(let j=i+1;j<C.length;j++){
   if(j>i+1&&String(C[j])===String(C[j-1]))continue;
   const [c,d]=C[j], V=U.filter((_,k)=>k!==(j-1));
   best=Math.min(best,1+Math.max(solve(budget,[...V,[a+c,b+d]]),solve(budget,[...V,[a+d,b+c]])));
  }
 }
 memo.set(key,best);return best;
}
for(let n=1;n<=18;n++)console.log([n,...Array.from({length:Math.min(6,n)},(_,j)=>solve(j+1,Array.from({length:n},()=>[0,1])))]);

```
