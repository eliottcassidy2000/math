# Gilbreath-safe wheel deletions can have arbitrarily long runs

**Infinite surrogate theorem.** Begin \(2,3,5,7,11\) and thin the remaining mod-six wheel in order. Suppose the retained consecutive half-gaps \(g_i\), starting with \((5-3)/2\), satisfy \(|g_{i+1}-g_i|\le2\). Then every positive left-edge row of the full absolute-difference triangle equals 1. This allows arbitrarily long runs of deleted wheel points, even in a thinning which eventually deletes nothing. It also allows zero-density thinning, with an exact maximal-growth quadratic example. These are wheel surrogates, not the prime sequence.

## An integer boundary certificate

Let \(D\) be one absolute adjacent-difference step. Beginning with the prime prefix through 11 fixes the first three half-gaps to \(1,1,2\). If the consecutive half-gap differences never exceed two, \(Dg\) is globally ternary and begins \(0,1\); \(D^2g\) is ternary and begins 1. An apex at the left edge of a bounded nonnegative row \([0,2]\) can equal 2 only if every entry in its initial cone belongs to \(\{0,2\}\). Here that is impossible past row \(D^2g\), since the leftmost seed 1 belongs to every such cone. This is the [maximum-parentage / Pascal criterion](https://github.com/eliottcassidy2000/math/commit/e9b685aeef9a10e75d3c5a7b9e8c25c6547cc55f), also treated in [Chase–Hunter–Tao](https://arxiv.org/abs/2607.08712). The half-gap boundary is therefore always 0 or 1. For the full sequence, \(D\) first gives the odd left entry 1 and even tail \(2g\); thereafter an existing edge 1 becomes \(|1-2x|=1\) exactly when the accompanying half-gap edge \(x\) is 0 or 1. This proves the claimed infinite certificate.

## Exact two-state multiplication-wheel rule

The unthinned mod-six half-gaps alternate 1 and 2. Encode the current start phase by \(p\in\{1,2\}\), the size of its first primitive half-gap. A retained half-gap is one contiguous bucket of primitive edges. Its weight and new phase are
\[
 \begin{array}{c|c|c}
 \text{bucket length}&\text{weight}&\text{new phase}\\ \hline
 2j&3j&p\\
 2j+1&3j+p&3-p .
 \end{array}
\]
Length \(m\) deletes exactly \(m-1\) candidates. In particular the bucket is legal iff its weight modulo three is either zero or \(p\). The two phases are exactly the two units of the mod-six multiplication table, and legal next gaps have the binary adjacency read \(\mathbf1_{|g'-g|\le2}\). The magnitudes are indispensable: the comparison order or wheel phase alone does not certify the bound.

Here is an explicit finite excursion deleting a run of exactly \(2k\) consecutive candidates, with no longer run anywhere and with the unthinned tail resumed thereafter. The phase at 11 is 1. Ascend with weights \(1,2,4,5,\ldots,3k+1,3k+2\). Descend with \(3k+1,3k-1,3k-2,\ldots,2,1\) (omit the part below 1), then resume \(2,1,2,1,\ldots\). Equivalently, on descent for \(j=k,k-1,\ldots,0\), append \(3j+1\) and, if \(j>0\), \(3(j-1)+2\). All buckets are odd, so the phases alternate. Weight changes are at most two, and maximal bucket length is \(2k+1\). This extends the previously discussed safe rule for isolated deletions without putting any absolute bound on a run.

## Quadratic tail and the metric optimum

After 11 retain exactly
\[
 p_j=11+2j^2,\qquad j=0,1,2,\ldots .
\]
Each \(p_j\) lies in the mod-six wheel: modulo three its value is 2 or 1. The consecutive half-gaps are \(2j+1\), so the certificate applies. This is the sparsest possible growth order in the slope-bounded class, and is pointwise extremal with first retained half-gap 1: every such class member has \(g_j\le2j+1\) and hence \(p_j-p_0\le2j^2\). Thus the retained sequence may have zero wheel density, yet any slope-capped sequence anchored this way contains at least order \(\sqrt{x}\) retained points through \(x\). The displayed example reaches that scale and has unbounded deleted runs.

The same explicit tail also avoids 5 and 7, by checking the square classes of \(-11/2\), so it is a surrogate in the mod-210 wheel after the prefix. More generally for any fixed finite set of odd primes one can choose \(a\) by CRT so that \(-a/2\) is a nonsquare at every wheel prime; then \(a+2j^2\) passes all those local wheel tests. This last observation is a tail construction only: attaching it to an arbitrary prescribed prefix requires the slope bound at the join. It gives no test for recognizing which surviving candidates are prime.

The prime-specific next question is sharper than such a run count: can the true gaps be reduced to a cone whose successive differences obey a local two-bound before the left boundary is reached? Arbitrarily long deletion runs alone do not settle that question.

## Finite replay

The code checks the quadratic mod-210 tail through \(j=512\) and 39 finite excursions with a resumed wheel, for 4,689 literal edge checks. The boundary theorem is independent of those cutoffs.


```js
let tested=0,edges=0;
function verify(xs){
 const g=xs.slice(2).map((p,i)=>(p-xs[i+1])/2);
 if(g.some((x,i)=>x<1||!Number.isInteger(x)||(i&&Math.abs(x-g[i-1])>2)))throw Error('slope');
 let a=xs.slice();for(let n=a.length-1;n>=1;n--){
  for(let i=0;i<n;i++)a[i]=Math.abs(a[i+1]-a[i]);
  if(a[0]!==1)throw Error('edge');
  edges++;
 }
 tested++;
}
const squares=Array.from({length:513},(_,j)=>11+2*j*j);
if(squares.some(x=>[2,3,5,7].some(q=>x%q===0)))throw Error('wheel');
verify([2,3,5,7,...squares]);
for(let k=0;k<=38;k++){
 const g=[];for(let j=0;j<=k;j++)g.push(3*j+1,3*j+2);
 for(let j=k;j>=0;j--){g.push(3*j+1);if(j>0)g.push(3*(j-1)+2);}
 for(let j=0;j<24;j++)g.push(j%2+1===1?2:1);
 let p=11;const xs=[2,3,5,7,p];let pStart=1,max=0;
 for(const h of g){
  const residue=h%3;if(residue&&residue!==pStart)throw Error('phase');
  const len=residue?2*((h-residue)/3)+1:2*h/3;
  if(residue)pStart=3-pStart;
  max=Math.max(max,len-1);
  p+=2*h;xs.push(p);
  if(p%3===0)throw Error('wheel exc');
 }
 if(max!==2*k)throw Error('omission maximum');
 verify(xs);
}
console.log({tested,edges});
```
