# The top of the signed-double triangle ledger is a dilute defect gas

Ramanujan's [anti-periodic sign-walk formula](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/ramanujan_signed_double_triangle_ledger_brownian_exit_limit_20261212.md) gives a Brownian bulk limit. The same exact identity gives a different result at a fixed distance from the maximum: its low-energy spectra have two parity sectors, and the first defect interactions can be counted exactly. This statement is about the switches of a **transitive base**, hence about the triangle statistic detected by the signed double's five- and six-decks, not a general deck-reconstruction theorem.

Write \(M_n\) for the maximum number of cyclic triangles in such a switched base, and count labelled inside sign words. For \(n=2r\) and \(0\le j<r\), the counts at level \(M_n-2j\) are
\[
2^{r-j+1}\binom rj
\quad(0\le j\le3),
\qquad
2^{r-3}\binom r4+2^{r-1}r
\quad(j=4).
\]
All odd deficits are absent. For fixed \(j\ge2\) and \(r\to\infty\), the leading displayed binomial term has additive error \(O_j(2^r r^{j-2})\). The first deficit is 2, and the maximum is \(M_n=n(n^2-4)/24\).

For odd n and \(n>2j\), the labelled count at level \(M_n-j\) is exactly
\[
2\,\frac{n}{n-j}\binom{n-j}{j}\qquad(0\le j\le4).
\]
The same leading term has additive error \(O_j(n^{j-2})\) for fixed \(j\ge2\) as \(n\) grows, and \(M_n=n(n^2-1)/24\). In particular there are just two maximum words at odd n, versus \(2^{n/2+1}\) at even n. At dyadic base orders we may divide the exact counts by \(2n\) to count unlabelled signed doubles, using the [free negacyclic action](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/ramanujan_signed_double_dyadic_base_almost_all_same_smith_20261212.md). For odd n the levels \(j\le4,\ n>2j\) correspond exactly to rotation classes of independent j-subsets of the n-cycle, since absolute heights of a walk determine it up to overall sign in those levels.

## Even base: defects in the even-height slots

Write \(S_i\) for the partial sign sums and \(y_i=S_i-S_n/2\). The triangle score is
\[
\tfrac14\binom n3+\tfrac{n^2}{8}-\tfrac12\sum_{i=0}^{n-1}y_i^2,
\qquad y_n=-y_0,\quad y_{i+1}-y_i=\pm1 .
\]
Conversely every such integer or half-integer walk compatible with the parity of n gives a unique inside word. When \(n=2r\) there are r even and r odd heights, giving energy at least r. The walk attains this with all even heights zero and all odd heights ±1. Negacyclically shifting the walk by one time step (and changing the sign of the coordinate that crosses the seam) exchanges the even-start and odd-start sectors bijectively, since it preserves squared energies and the antiperiodic step condition. Count the even-start sector and double.

There are r even-height slots on a cycle, with each neighbouring pair linked by exactly one odd-height slot; the last link looks at the negative of the first even height. A nonzero even height costs its square divided by 4 in *units of two lost triangles*. An odd height costs \((y^2-1)/4\) in the same units. For a chosen support of exactly j nonzero even slots at heights ±2, with all odd slots at ±1, each block of nonzero slots has exactly two sign choices. Even across the twisted seam a block has no consistency obstruction because \(j<r\) leaves at least one zero. If there are b such blocks then exactly \(r-j-b\) links join two zeros, and their intervening ±1 values are free. All other intervening values are forced. Thus the \(2^b\) sign choices cancel the \(2^{-b}\) missing free choices, leaving exactly \(2^{r-j}\) words per support per start sector.

For a higher defect, an odd height ±3 costs two extra units and needs nonzero even heights at both adjacent slots. An even height ±4 costs four units alone and also requires an adjacent odd height outside ±1. Thus no other cases can appear through j=3. At j=4 there is exactly one additional kind: an adjacent pair of nonzero even slots, with its shared odd slot elevated to ±3. There are r possible marked links and \(2^{r-2}\) words per link per start sector, giving the correction. In general every exceptional configuration has at most \(j-2\) nonzero even slots; for each fixed support there are at most \(O_j(2^r)\) choices (only \(O(j)\) incident links are not two-zero links, and all charged heights have bounded magnitude). This proves the stated error without a convergence approximation.

## Odd base: hard-core defects

When n is odd, all heights are half-integers. The minimum squared energy is \(n/4\), attained exactly by the two alternating walks at ±1/2. The next height magnitude, 3/2, costs one lost triangle; two such slots cannot be adjacent. A height of magnitude at least 5/2 costs at least three lost triangles and needs neighbours of magnitude at least 3/2, so first occurs at deficit at least five in the range \(n>2j\). An independent set of j slots therefore gives a walk of deficit j by replacing their absolute values by 3/2. The step sign flips exactly across the adjacent pairs of low heights, so there are \(n-2j\) flips, odd as required at the seam. An initial sign fixes the rest, giving exactly two walks. There are \(n\binom{n-j}{j}/(n-j)\) independent j-subsets of a cycle (choose the strictly positive gaps between marked positions, then divide by the j choices of root, with the empty case read as 1). Higher configurations use at most \(j-2\) elevated sites and have bounded heights; each absolute sequence still gives at most two signed sequences because at each step the permitted relation of the signs is fixed. The asymptotic remainder follows.

## Replay

```js
const choose=(a,b)=>{if(b<0||b>a)return 0;let x=1;for(let i=1;i<=b;i++)x=x*(a+1-i)/i;return Math.round(x);};
let words=0,formulas=0;
for(let n=2;n<=18;n++){
 const peak=n%2?n*(n*n-1)/24:n*(n*n-4)/24,tab=new Map;
 for(let w=0;w<(1<<n);w++){
  const X=Array.from({length:n},(_,i)=>1-2*(w>>i&1));
  let y=-X.reduce((a,b)=>a+b,0),Q=0;
  for(const x of X){Q+=y*y;y+=2*x;}
  const c=(2*choose(n,3)+n*n-Q)/8,D=peak-c;
  if(D<0||D%1||n%2===0&&D%2)throw Error("ledger parity");
  if(n<=8){let v=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)v+=+(X[i]===X[k]&&X[i]!==X[j]);if(v!==c)throw Error("triangle");}
  tab.set(D,(tab.get(D)||0)+1);words++;
 }
 if(n%2){
  for(let j=0;j<=4&&2*j<n;j++){
   const expected=Math.round(2*n/(n-j)*choose(n-j,j));
   if((tab.get(j)||0)!==expected)throw Error([n,j,expected,tab.get(j)]);formulas++;
  }
 }else{
  const r=n/2;
  for(let j=0;j<=4&&j<r;j++){
   const expected=2*(choose(r,j)*2**(r-j)+(j===4?r*2**(r-2):0));
   if((tab.get(2*j)||0)!==expected)throw Error([n,j,expected,tab.get(2*j)]);formulas++;
  }
 }
}
return {words,formulas};
```

Archive cues: [Rule 30's phase-locking proof](https://github.com/eliottcassidy2000/math/commit/f32352cdce3378c74bcf470d0f0b2cb5a6aeb9ef) suggested isolated defects versus interacting clusters; [the dyadic two-sentinel elimination](https://github.com/eliottcassidy2000/math/commit/a5eea3b0a70cea310de371cc7b8edbf3fa6b46ea) suggested blocking two parity rows before counting; [the signed Vandermonde expansion](https://github.com/eliottcassidy2000/math/commit/44589f5cf4fb006614684b768762a55c2d93a499) suggested keeping a cancellation exact rather than replacing the block factors by an estimate. No Smith class is imposed on the rare edge counts.
