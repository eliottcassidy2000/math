# A fixed count on the Pascal cycle bank is exactly an Erdős subset-sum read

The [balanced repair polynomial](https://github.com/eliottcassidy2000/abstract-structures/blob/52cf8c553bed751f91a9984ae3541c1b6de32a49/concepts/exact-vs-noisy-traces/gilbreath-ragged-pascal-balanced-repair-spectrum.md) tests one physically named tape. Here ask the stronger question: can a single count distinguish *every* completion in one parity class?

## Exact equivalence on the independent-cycle rung

In the [binary Pascal graph](https://github.com/eliottcassidy2000/math/blob/0819ade895fb4498295c39140e8cf6327b3b0282/research/gilbreath-ragged-gap-pascal-series-parallel-graphic-decoder.md), choose L=rQ and s=L−Q, with r≥2 and Q powers of two. The parity kernel is an arbitrary Q-bit word repeated r times. Hide all positions in β≤Q of those independent length-r cycles and no others. If the i-th cycle contains w_i ones in the reference tape, flipping it changes the total count by r−2w_i=2a_i, where a_i lies between −r/2 and r/2. Every such assignment of a_i is realizable by a binary reference tape. The whole list of 2^β counts is therefore a translation and dilation of the subset sums of the a_i. A negative sign is removable by complementing the corresponding choice and translating the output. A zero charge is automatically invisible.

It follows that **there exists** a reference tape whose count separates the entire parity class iff there exist β positive integers at most r/2 with all subset sums distinct. If f(β) is the minimum possible largest integer for that problem, the least allowed length r is the first power of two at least 2 f(β). This is a two-way construction, not a resemblance to [Erdős's question](https://arxiv.org/abs/2006.12988). The [Dubroff–Fox–Xu lower bound](https://doi.org/10.1137/20M1385883) and binary weights give

    2 binom(β,floor(β/2)) ≤ r ≤ 2^β.

The upper bound has the required dyadic length. Erdős's proposed exponential lower bound is equivalent to a uniform bound on the number of dyadic r-rungs this scalar register can save relative to r=2^β.

For β=1,...,8 the exact minimum r is **2,4,8,16,32,64,128,256**. It suffices to rule out the preceding dyadic level; the following exhaustive bitset replay does that. The variance cut says Σ a_i²≥(4^β−1)/3, since the variance of 2^β equally likely distinct integers is minimized by consecutive integers, whereas the subset-sum variance is Σ a_i²/4.

```js
function preceding(k) {
 const M=2**(k-2), req=(4**k-1)/3;
 const cap=[0]; for(let j=1;j<=k;j++)cap.push(cap.at(-1)+(M-j+1)**2);
 let nodes=0;
 function go(todo, next, sq, seen) {
   nodes++;
   if(todo===0)return true;
   if(sq+cap[todo]<req)return false;
   for(let a=next;a<=M-todo+1;a++){
     if(sq+a*a+cap[todo-1]<req)continue;
     const shifted=seen<<BigInt(a);
     if(!(seen&shifted)&&go(todo-1,a+1,sq+a*a,seen|shifted))return true;
   }
   return false;
 }
 const hit=go(k,1,0,1n);
 return [k,M,hit,nodes];
}
console.log(Array.from({length:7},(_,i)=>preceding(i+2)));
```

Node counts for k=2,...,8: 1,1,1,1,1,175,757519, all no-hit. The case β=1 needs a nontrivial cycle and is immediate.

## How bad can count ambiguity be?

If exactly h of the β charges are nonzero, the maximum possible multiplicity of a count transcript is precisely

    2^(β−h) binom(h,floor(h/2)).

After replacing negative charges by positive via changed reference choices, equal subset sums form an antichain, because proper inclusion strictly increases positive weight. Sperner's bound follows also by counting chains induced by all permutations, on which at most one subset can occur. The zero charges contribute the independent factor 2^(β−h). Equality is attained by taking all nonzero charges equal to one, possible even on length-two cycles. This gives the sharp worst conditioned fiber, not an estimate for random prime bits.

By contrast, a **single specified** reference may have a unique transcript even at r=2 and arbitrarily large β: take every a_i positive, so only the empty switch set has zero total change. This explains why the earlier count-certified tape is much easier than a uniformly invertible decoder. Compare the [old marked cycle-winding lattice](../05-knowledge/results/four_adic_gluing_and_six_edges_20261209/README.md): keeping the integer seam can resolve what a binary quotient loses, but its usable bounded witnesses are stricter than its abstract lattice rank. None of these statements is a bound on the distribution of actual prime gaps or a proof of Gilbreath.
