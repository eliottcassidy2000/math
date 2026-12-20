# The all-prime two-corner rule has a six-competitor margin

**Proved in the structured logarithmic height model.** Under the [all-prime two-corner rule](https://github.com/eliottcassidy2000/math/blob/5fe7da87a637e4985ee9a99c967d754dfe8fa051/research/bsd-log-weighted-all-prime-ferrers-two-corners.md), the first optimum is a bottom or top corner. Here is an exact test of its vulnerability to omitted or reweighted prime charts.

Take \(k\) integer labels from \([0,n-1]\) including \([0,F-1]\), with \(1\le F<k<n\), and write \(d=n-k\). Set \(a_i=i+z_i\) for the labels in sorted order, and use one nonnegative jump coordinate per cut \(c=F,\dots,k\); a jump at \(c\) increases all \(a_i\) with \(i\ge c\). The jump at \(k\) changes no label, so include it as slack and make the sum of jumps \(d\). Write \([c:h]\) for jump \(h\) at cut \(c\). Bottom and top are \([k:d]\) and \([F:d]\). The objective is \(\log\prod_{i<j}(a_j-a_i)-\lambda\sum_i a_i\).

**Exact result.** Among label sets other than the top and bottom, at least one minimizer is on this list of at most six:
- \([F+1:d]\) and \([k-1:d]\), only if \(F+1\le k-1\).
- \([F:d-1]+[F+1:1]\) and \([F:d-1]+[k:1]\), if \(d\ge2\).
- \([k:d-1]+[F:1]\) and \([k:d-1]+[k-1:1]\), if \(d\ge2\).

Duplicates are harmless. With \(d=1,k=F+1\) there are no interior label sets at all.

## Why it is six

Remove the two corners by capping their jump coordinates at \(d-1\). For \(d\ge2\) the resulting polytope has only pure interior jumps, or splits with \(d-1\) on an end and one at another cut. Indeed, with no saturated upper caps any vertex has just one nonzero coordinate, by the simplex equality. With one saturated cap the remaining mass one must be on one cut, and both caps can saturate simultaneously only at \(d=2\). For \(d=1\) simply use the simplex on interior cuts. These vertices are integral. The objective is concave on this polytope, so it attains its minimum at a vertex.

For a pure jump the cost is strictly concave in the cut, as in the two-corner proof, so only the first and last interior cuts matter. For a split with the big jump at \(k\), moving the remaining one-unit jump is the single-jump case of width one, with the same concavity. For the big jump at \(F\), the baseline labels are \(a_i=i+(d-1)\mathbf1_{i\ge F}\). The increment in log Vandermonde caused by a one-unit jump at \(c\) is the sum of \(\log(1+1/(a_j-a_i))\) over \(i<c\le j\). Moving the cut from \(c\) to \(c+1\) adds the new terms with \(i=c\) and removes the old terms with \(j=c\). Telescoping gives the forward difference
\[
\log(k-c)-\log\!\left(
\frac{(c-F+1)(c+d)}{c-F+d}\right)+\lambda,
\qquad F+1\le c\le k-1.
\]
The first term decreases; the argument of the second logarithm increases, since \(x(x+F+d-1)/(x+d-1)=x+Fx/(x+d-1)\) increases for \(x=c-F+1>0\). The minimum over the allowed range is therefore at \(F+1\) or \(k\). This yields the list.

## What the margin buys

Let \(\Delta\) be the minimum listed cost minus the better corner cost, or \(+\infty\) if there is no competitor. It is strictly positive by the two-corner theorem, even when the two corners tie. If a change of prime weights perturbs **cost differences** by less than \(\Delta\), no interior set can become an optimum. This assertion concerns the oscillation of the perturbation, not the absolute size of any one cost.

One prime can already exceed the margin: for \(n=4,k=2,F=1\), at the two-corner tie \(\lambda=(\log3)/2\), the interior pair \(\{0,2\}\) is above the corners by \(\log2-\lambda>0\). Dropping only the 2-adic chart removes \(\log2\) from its cost and nothing from either corner, so now the interior pair wins by \(\lambda\). Thus the all-prime hypothesis cannot be replaced by a generic three-chart heuristic or an unmarked uniform discount.

The structural match is the [two-sided Mondrian rounding slack](https://github.com/eliottcassidy2000/math/commit/d159926b765db6fbe729b25f6266506ed5a0427c): naming the near-boundary split lets one price how far local perturbations can move the optimizer. Compare also the [one-height ledger](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd). This result is about the abstract common-label ordinary model. It does not establish common witnesses for separately optimized local costs, mixed-family transfer, or endpoint saturation.

## Replay

2,288 exhaustive host/slope comparisons with floating-point log evaluations; the proof above is exact.

```js
function candidates(F,k,d){
 const m=[];
 if(F+1<=k-1)m.push([[F+1,d]],[[k-1,d]]);
 if(d>=2)m.push([[F,d-1],[F+1,1]],[[F,d-1],[k,1]],[[k,d-1],[F,1]],[[k,d-1],[k-1,1]]);
 return m.map(A=>Array.from({length:k},(_,i)=>i+A.reduce((z,[c,h])=>z+(i>=c?h:0),0)));
}
const score=(A,z)=>A.reduce((s,v,i)=>s-z*v+A.slice(0,i).reduce((v2,w)=>v2+Math.log(v-w),0),0);
let checks=0;
for(let n=3;n<=13;n++)for(let k=2;k<n;k++)for(let F=1;F<k;F++){
 const d=n-k, B=Array.from({length:k},(_,i)=>i),T=B.map(i=>i+(i>=F?d:0));
 let W=[];
 for(let m=0;m<2**n;m++){const A=Array.from({length:n},(_,i)=>i).filter(i=>m&(1<<i));if(A.length!==k||A[F-1]!==F-1||String(A)===String(B)||String(A)===String(T))continue;W.push(A)}
 const C=candidates(F,k,d).filter(A=>String(A)!==String(B)&&String(A)!==String(T));
 const l=(score(T,0)-score(B,0))/(d*(k-F));
 for(let z of [-1,0,.1,.5,1,l,l-.02,l+.02]){
  const a=Math.min(...W.map(A=>score(A,z))),b=Math.min(...C.map(A=>score(A,z)));
  if(a!==b&&Math.abs(a-b)>1e-9)throw Error('margin');
  checks++;
 }
}
console.log(checks);
```
