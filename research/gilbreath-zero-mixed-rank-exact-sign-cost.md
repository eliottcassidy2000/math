# Exact price of killing every mixed fourth-bit read

At dyadic width P=2^d≥8 take any reference in the frozen signed Gilbreath transport. Call a gate invisible if its isolated change vanishes mod four. Let M be the fourth-bit mixed span from pairs of such gates, and let r denote the third-bit linear rank on the same edit set. **If M=0, precisely the following ranks, costs and densities occur:**
\[
0\le r\le P/4,\qquad
\min \#\{\text{negative reference signs}\}=3^{d-1}-P/2-r,
\qquad
\Pr(r=j\mid M=0)=2^{-P/4}{P/4\choose j}.
\]
The minimum to erase every mixed read is thus \(3^{d-1}-3P/4\), strictly below the minimum \(3^{d-1}-P/2\) to erase every single read too. At that cheaper minimum the linear rank is necessarily P/4. If M=0, interactions of any order ≥2 vanish over the integers, and the surviving single effects give exactly \(2^r\) distinct integer coefficient rows. This classifies frozen references, not sign patterns occurring at the prime wall.

## Earlier witnesses exist everywhere except height one

Use forward coordinates h=(v,j) with v measured above the source row, N=P−1. Invisibility means j & v is nonzero, since N−v complements the binary mask v. An earlier gate g=(u,i) has odd bridge to h precisely when i−j is a submask of v−u. For every invisible h with v>1 we can choose one invisible earlier gate with an odd bridge:
- v even: (u,i)=(1,j or 1). The index increments by zero or one, both allowed.
- v odd and j odd: choose (1,j).
- v odd and j even: choose (v−1,j), since j shares a one with v away from its lowest bit.

All gates in this list are in their triangular domains since the indices are interior for h. By the [paired-edit formula](https://github.com/eliottcassidy2000/math/blob/c8a6274f14dfb93dd1f9ec5ed9a90a9dfd354fef/research/gilbreath-paired-invisible-edits-full-fourth-bit-span.md), M=0 iff every invisible gate at height at least two has downstream sum divisible by four. No requirement falls on height one.

## The equality over the integers and its cost

Index gate rows backward by n=N−v, so the deepest gate row is n=P−2. The downstream sums propagate as sums of two adjacent signed entries. Until and including n=P−3, the above divisibility forces exact zero at every even Pascal entry: starting at the unit apex, possible sums at the next row are only 0, ±1, ±2, and the only even one divisible by four is zero. Equivalently, through gate row n=P−4 the signed nonzero entries must alternate along each contiguous run. This adapts [Hardy's exact cancellation construction](https://github.com/eliottcassidy2000/math/blob/72730b6fdea03661a670d19f8b56878a680d971f/research/gilbreath-all-order-invisible-cancellation-reference.md), but leaves the very last pairs unforced.

For even n the nonzero entries of the binary Pascal row are isolated, so no signs need be changed there. For odd n each adjacent nonzero pair starts at an even index. Its two inputs before the row's signs are copies of one signed unit from the preceding even row. Alternation needs exactly one negative per pair; along each even-length run one may select the alternating signs starting with either orientation, paying exactly this lower bound. Thus the mandatory cost on odd rows n≤P−5 is \(\sum 2^{\mathrm{wt}(n)-1}=3^{d-1}-3P/4\): sum first over all odd rows including n=P−1, then remove rows P−1 and P−3.

Row P−3 has P/4 nonzero runs of length two, at indices 4t,4t+1. If a pair has equal signed values, there is a surviving height-one downstream sum ±2 at index 4t+1; otherwise it is zero. These height-one masks are pairwise disjoint and each isolated integer response is ±4 on its two adjacent source coordinates. Exactly r agreeing pairs give rank r. Equal signs can be free, and exactly one negative is required for each disagreeing pair. Under the uniform reference conditioned on M=0, this row's signs are unrestricted and the independent pairs agree with probability one half. That proves both the minimum formula and the binomial law. It also proves that the density of M=0 is \(2^{P/4}\) times Hardy's complete-cancellation density.

Finally, in a multi-edit interaction of order at least two the last edited gate has height at least two. Its downstream sum is exactly zero. All such interactions vanish over the integers, rather than just in the fourth bit. Disjoint surviving masks give the stated integer-row count.

## Exact replay

At width eight, exhaust the 19 visible reference signs; the 9 invisible reference signs can be ignored for this histogram because they multiply zero until the free final row, whose signs do not affect its own activation. The exact counts at ranks 0,1,2 are 8192, 16384, 8192; their minimum negative counts are 5,4,3.

```js

function pc(x){let w=0;while(x){x&=x-1;w++;}return w;}
function visible(P,n,i){return (i&n)===i;}
function run(P){
 const nG=3**Math.log2(P)-P;
 const hist=Array(P/4+1).fill(0),min=Array(P/4+1).fill(Infinity);
 const incoming=[];
 for(let u=1;u<P;u++) for(let i=1;i<P-1-u;i++)if(!visible(P,P-1-u,i)){
  if(u>1){
   const [v,j]=u%2===0?[1,i|1]:i%2?[1,i]:[u-1,i];
   if(v>=u||visible(P,P-1-v,j)||j-i<0||((j-i)&(u-v))!==j-i)throw [P,u,i,v,j];
  }
  incoming.push([u,i]);
 }
 for(let w=0;w<(1<<nG);w++){
  let b=0,prev=[],lin=0,quad=0;
  for(let n=0;n<=P-2;n++){
   const y=[];
   for(let i=0;i<=n;i++){
    const s=n===0?1:(prev[i]||0)+(prev[i-1]||0);
    if(!visible(P,n,i)&&(s&3)){
      if(n===P-2)lin++;else quad++;
    }
    y.push(visible(P,n,i)&&((w>>b++)&1)?-s:s);
   }
   prev=y;
  }
  if(quad===0){hist[lin]++;min[lin]=Math.min(min[lin],pc(w));}
 }
 return {P,hist,min};
}
const p=run(8);
if(JSON.stringify(p.hist)!=="[8192,16384,8192]"||p.min.join()!=="5,4,3")throw p;
console.log(p);
```
