# A full-span nonlinear rule can keep the chain rule until the very last distance

[Weil's finite-radius criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1797043611518009) tests the distances at which one input toggle can change two inner outputs. His isolated-marker family protects about half the inner span. The exact optimum is all but **one** of the distances, even when every bit is essential, and more than 5.4% of long single-word markers achieve it.

## The exact marker test and sharp span

On the integer line let an inner rule output 1 iff its L-site input equals a fixed binary word w of length L. Every input bit is essential. At displacement d with 1≤d<L, place the two marker windows side by side with overlap of length h=L−d. A single toggle can change both outputs if and only if the prefix and suffix of w of length h have Hamming distance at most one:
* If the overlaps agree, realize both markers and flip any shared bit. Both turn off.
* If they disagree in one bit, realize one marker before the flip and the other afterward. Outside the overlap the two assignments are independent.
* If both outputs change, their marker occurrences must be realized either on the same input or on the two inputs separated by one toggle. The overlap can therefore disagree in at most one bit.

Thus a marker is optimally protected if every overlap of lengths 2,…,L−1 has at least two mismatches. This is a Hamming-error version of the prefix/suffix distinction used in [non-overlapping codes](https://arxiv.org/abs/1303.1026), with length-one overlaps intentionally exempt.

The word 0·1^(L−2)·0 is protected for every L≥2. At any overlap of length ≥2 and <L, its first and last positions disagree while the interiors match. Its only forbidden distance is therefore L−1. This is optimal even among arbitrary rules with both endpoints essential: two support windows separated by L−1 share only that one endpoint bit, and one can independently set the two sides to make their endpoint derivatives nonzero. The inner rule works with **every outer rule of span at most L−2**, and a quadratic outer rule at separation L−1 fails. This is a one-toggle statement on the line, not a universal chain rule on short rings with aliasing.

## Density of optimal markers

There is a limit θ for the fraction of protected binary words as L→∞. It lies in the certified interval
```
0.05446734… ≤ θ ≤ 0.05550495… .
```
Fix an overlap length h and set d=L−h>0. The h equality/mismatch bits along edges (i,i+d) are independent fair bits: the edge graph is a disjoint union of paths, and its differences are independent under fair input bits. Thus the failure probability for this overlap is (h+1)/2^h. The union bound for all h>K is at most (K+3)/2^K, uniformly in L. In contrast, all tests at h≤K depend only on the first and last K bits. For L≥2K these are independent, and their passing fraction θ_K does not depend on L. As K grows, θ_K decreases to a limit; the uniform tail bound proves the finite-word proportions tend to this same θ and supplies certified error bars.

For K=14, an exact recursion counts 14,899,494 pairs of length-14 shores that survive all tests, out of 4^14. Extend a prefix by appending one bit and a suffix by prepending one bit; retain the pair iff their new XOR has at least two 1s. No independence assumption across overlap lengths is made. Subtract at most 17/2^14 for the untested long overlaps to obtain the interval.

This gives exponentially many full-dependence nonlinear local rules at the sharp tolerance limit, not just a single rare example. It does not classify general truth tables with that tolerance.

```js
const count=[0,4];
function go(h,p,s){
  if(h===14)return;
  for(let a=0;a<2;a++)for(let b=0;b<2;b++){
    const x=(p<<1)|a,y=(b<<h)|s,d=x^y;
    if((d&(d-1))===0)continue;
    count[h+1]=(count[h+1]??0)+1;go(h+1,x,y);
  }
}
for(let p=0;p<2;p++)for(let s=0;s<2;s++)go(1,p,s);
console.log(count);
```
