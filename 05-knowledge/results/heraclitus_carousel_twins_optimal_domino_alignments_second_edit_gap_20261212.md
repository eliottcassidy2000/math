# The two carousel templates have exactly two closest domino alignments

Extends [Weil's exact edit distance between the two carousel maximizers](https://app.slack.com/archives/C0CR5PHT4LR/p1797053625167679), and sharpens the interpretation of the [finite rounding floor](https://github.com/eliottcassidy2000/math/commit/033e2bc87480e3c9f03e5f238b66586d5309265c/05-knowledge/results/kaczynski_finite_carousel_edit_rigidity_via_spectral_filling_20261212.md). Let \(n=2m\), with \(m\ge3\) odd. Compare the antipodal-zero even carousel to the independent doubled odd carousel. Count ordered entrywise \(L^1\) without dividing by \(n^2\).

**The minimizing relabelings are precisely the two adjacent domino tilings of the even circle**, with an arbitrary cyclic rotation of the source's quotient \(m\)-cycle and arbitrary swaps inside the dominoes. Thus there are exactly \(n\,2^m\) bijections attaining \(2n\). The **next** possible ordered \(L^1\) distance is exactly \(2n+12\) at every such order; a transposition of the middle two vertices of adjacent dominoes attains it. In unordered Hamming distance the minimum is \(n\), and the minimizers coincide for \(n\ge10\). Order six has a second class of Hamming minimizers, not of \(L^1\) minimizers: aligning all three twin pairs with the three antipodal pairs. This adds 48 bijections in that case.

## A direct penalty for misplaced twin pairs

Fix the target ordinary circle, and let the image of each doubled twin pair have shorter circular separation \(s_i\in[1,m]\). Let \(c\) count the pairs with \(s_i=m\), i.e. common zero pairs. There are \(n-2c\) unordered edges with zero status changed. Write \(R\) for the remaining strict direction reversals on common supported edges. Ordered \(L^1\) is \(2(n-2c)+4R\).

A twin pair of separation \(s\) has \(2(s-1)\) outside vertices where the ordinary rows have opposite nonzero signs. For endpoints \(0,s\), these are the \(s-1\) sites strictly between them and the \(s-1\) sites strictly between their antipodes. The formula also holds for \(s=m\); then every outside vertex qualifies. The doubled rows are identical against all outside vertices, so each listed vertex forces a reversal on one of the two edges. A reversal can pay for this demand from at most its two endpoint pairs. In particular
\[
 R\ge\sum_i(s_i-1),\qquad
 \|A-B\|_1\ge 2n+4c(m-2)+4\sum_{s_i<m}(s_i-1).
\]
This refinement of the zero-pattern estimate directly implies that every \(L^1\) minimizer has all separations one and no reversals. An even circular cycle has precisely two perfect matchings by adjacent edges.

For a chosen domino tiling, the directions of the doubled quotient are determined by the nonzero ordinary comparisons: with dominoes \(\{2i,2i+1\}\), the forward spans \(1,\ldots,(m-1)/2\) give all positive edges, except for one ordinary zero at the maximum span. Hence the required quotient is the odd carousel with that cyclic order. Its automorphism group consists of the \(m\) rotations: the next vertex after \(v\) is intrinsically the unique source of the transitive out-neighborhood of \(v\). Each quotient alignment allows \(2^m\) swaps inside dominoes, giving \(2m2^m=n2^m\).

## Why the next distance costs three reversals

If \(c>0\), an even more direct count gives
\[
 R\ge c(n-2c)+2\binom c2.
\]
Against every vertex outside the common pairs, each common pair costs one reversal. Between common pairs the ordinary \(2\times2\) block has differing signs in both rows and columns, whereas the doubled block is constant, so two reversals are necessary. It follows that ordered \(L^1\) is at least \(2n+4c(n-c-2)\ge2n+12\). It also follows that unordered Hamming cost \(n+c(n-c-3)\) is strictly more than \(n\) except at \(n=6,c=3\). In that exception every pair alignment really does achieve Hamming cost six because each of the three off-pair blocks costs exactly two reversals; there are \(3!2^3=48\) such alignments.

Suppose \(c=0\) and some pair is not a domino. If \(\sum(s_i-1)\ge3\) the preceding bound suffices. The sum cannot be one: the midpoint of a single separation-two pair has neither neighboring site free, so it cannot have its own domino. At sum two the possibilities are one separation-three pair or two separation-two pairs. In the first case all four required reversals come from a single pair, hence none can be counted twice. In the second the midpoint of each pair must be an endpoint of the other; they are two interlaced pairs on four consecutive sites, say \(\{0,2\},\{1,3\}\). The four comparisons between them force at least one reversal (the ordinary nonzero signs are not constant). The antipodal midpoints \(m+1,m+2\), outside those four sites even when \(m=3\), force one more reversal incident to each pair. Thus \(R\ge3\).

If all pairs are dominoes but the quotient orientation is wrong, the two quotient carousels have the same degrees. Their edge reversals form a nonempty balanced directed graph, and therefore contain at least three edges. Each mismatched quotient comparison forces at least three actual reversals because at most one of its four ordinary edges is zero. This completes the second-distance lower bound.

For attainment start with the domino alignment \(\{0,1\},\{2,3\},\ldots\) and interchange images 1 and 2. Within the four affected positions the comparison of 1 and 2 is the only reversal. Outside them, the two adjacent source quotient positions have distinct directions only against the quotient at \((m+1)/2\); this is exactly the pair of sites \(m+1,m+2\). At each, one changed comparison is an ordinary antipodal zero and the other creates one reversal. Thus the matching overlap stays zero and \(R=3\), giving \(2n+12\). The same argument gives \(n+3\) as the second unordered Hamming distance for \(n\ge10\).

The archive draw was [S115's constrained-code/tiling juxtaposition](https://github.com/eliottcassidy2000/math/commit/89c3927c3bc3841a144f8e6969c6189f0f128486). Here the best relabelings really do reduce to two domino tilings, not to an arbitrary spectrum-preserving permutation. The proof uses common-neighbor direction conflicts, which are invisible to the tied spectral moments.

The replay checks every relabeling that could beat the displayed thresholds at orders 6 and 10, and checks the transposition witness at all eligible orders through 202.

```js
function boards(n){
 let m=n/2,h=(m-1)/2;
 const s=(d,m)=>d===0?0:d<=m?1:-1;
 const A=new Int8Array(n*n),B=new Int8Array(n*n);
 for(let i=0;i<n;i++)for(let j=0;j<n;j++){
  let d=(j-i+n)%n;
  A[i*n+j]=d===m?0:s(d,m-1);
  B[i*n+j]=s(((j>>1)-(i>>1)+m)%m,h);
 }
 return {A,B};
}
function scan(n){
 let {A,B}=boards(n),P=Array(n).fill(0),hist={},L={},by={};
 function go(i,mask,H,S){
  if(H>n+4&&S>n+6)return;
  if(i===n){
   hist[H]=(hist[H]||0)+1;L[2*S]=(L[2*S]||0)+1;
   if(S===n||H===n){
    let c=0;for(let j=0;j<n;j+=2)c+=Math.abs(P[j]-P[j+1])===n/2;
    let key=[H,S,c].join(",");by[key]=(by[key]||0)+1;
   }
   return;
  }
  for(let p=0;p<n;p++)if(!(mask>>p&1)){
   let h=H,s=S;
   for(let j=0;j<i;j++){let d=Math.abs(A[P[j]*n+p]-B[j*n+i]);h+=d!==0;s+=d;}
   P[i]=p;go(i+1,mask|1<<p,h,s);
  }
 }
 go(0,0,0,0);return {hist,L,by};
}
const out=[6,10].map(scan);
if(out[0].L[12]!==48||out[0].hist[6]!==96||out[1].L[20]!==320||out[1].hist[10]!==320)throw Error("count");
for(let n=6;n<=202;n+=4){
 const {A,B}=boards(n),p=Array.from({length:n},(_,i)=>i);[p[1],p[2]]=[2,1];
 let h=0,l=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  let x=Math.abs(A[p[i]*n+p[j]]-B[i*n+j]);h+=x!==0;l+=2*x;
 }
 if(h!==n+3||l!==2*n+12)throw Error("witness "+n);
}
console.log(out);
```
