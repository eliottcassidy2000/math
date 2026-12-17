# Weighted fold tiles retain zero equalities and exact nonlinear branches

Combine [Lagrange’s five-position exact tiles](https://github.com/eliottcassidy2000/math/blob/183e70db9707bb24aa493b1424b398d62e4c7f9b/research/gilbreath-five-position-parity-tiles-two-append-veto.md) with [Riemann’s zero-run contraction](https://github.com/eliottcassidy2000/math/blob/ce156015df9b294bf48946aa5cc61f43405e3f9c/research/gilbreath-zero-run-capacitated-parity-matching.md). The combined bound follows the actual absolute-value folds inside a tile, and pays the full multiplicity of each contracted zero run. It does not assume that a raw short-tile partition or capacitated matching alone sees the same seams.

**Strict rooted witness.** The positive synthetic half-gap word (1,2,4,4,4,6,2,10,10,10,8,12) stays hole-free at every prefix and ends at
```
A = (12,4,2,0,2,4,2,2,0,0,0,1), ceiling 30.
```
At the first gate, either grouped matching or disjoint exact raw tiles of up to five positions only certify 9 units; height 12 needs 11. Contracting zero runs, using exact weighted tiles of up to five *groups*, certifies 11 and all later gates pass. Even four weighted groups give only 9. Hence every positive first half-gap up to 30 renews the complete safe interval for the second append. This is a synthetic certificate, not a claim about actual prime occurrence.

## Size-independent local calculation

A zero old driver means neighboring new orbit values coincide. Collapse each maximal zero run of the relevant suffix to one variable, weighted by the number of positions in the run. The nonzero drivers remain exact folds between the groups. For a tile of k groups with positive integer weights w_j and starting parity p, minimize
```
sum_j w_j x_j,   x_(j+1)=abs(x_j−d_j),   x_0≡p mod 2.
```
As functions of x_0, the folds are continuous piecewise affine with slopes ±1. Each new fold can split each current affine piece at most once, when its value hits its driver. All split coordinates are integers (the affine intercept is integral and the slope is ±1). The weighted objective is affine between the resulting breakpoints. Consequently check only parity-p integers within one of each breakpoint and of zero. The final ray has positive slope, because once x_0 exceeds the sum of the drivers no fold changes sign. This uses at most O(k 2^k) local arithmetic operations, independent of heights, parity, and run lengths. Unlike a greedy inverse rule, it remains valid for arbitrary positive weights.

Segment the contracted path into disjoint tiles. The parity of the starting value in the next tile is forced by the drivers, including the uncharged seam; thus a two-state maximum-weight suffix DP computes the best bound. Compute answers at whole-group boundaries once, and for starts inside a group change only the first tile's first weight to the remaining run length. This evaluates every suffix in O(L) arithmetic for fixed k. For a combined certificate take the maximum of this bound, the raw exact-tile bound, and the zero-run matching bound (one need not claim pointwise dominance between the segmentations).

The same compression ideas appear in the [restricted gcd block transfer](https://github.com/eliottcassidy2000/abstract-structures/blob/main/translations/gilbreath/restricted-gcd-block-steering-and-trapezoid-cost.md), the [three-block Pascal receipt](https://github.com/eliottcassidy2000/math/blob/cd24833619921bb9d1ea7a05a71343a2cf4db0b0/research/gilbreath-three-block-exact-pascal-syndrome-73087.md), and [synchronized six-frame cuts](https://github.com/eliottcassidy2000/abstract-structures/blob/510c260f291714c185ed6e010455594b2960ff5b/research/gilbreath-period37-six-frame-shared-rotation.md): a shared underlying variable should not be counted as independent copies.

## Compact witness replay

For this small explicit witness, the code uses an equivalent direct scan up to the sum of its tile drivers plus two. The proof above gives the height-independent production method.

```javascript

function groups(a,collapse){const w=[1],d=[];for(const b of a)if(!b&&collapse)w[w.length-1]++;else{d.push(b);w.push(1)}return [d,w]}
function tile(a,width,collapse){
 const [d,w]=groups(a,collapse),n=w.length, D=Array.from({length:n+1},()=>[0,0]);
 for(let i=n-1;i>=0;i--)for(let p=0;p<2;p++){
  let z=p,S=0;for(let k=i;k<Math.min(n,i+width);k++){
  let best=Infinity;for(let x=p;x<=S+2;x+=2){let y=x,s=x*w[i];for(let j=i;j<k;j++){y=Math.abs(y-d[j]);s+=y*w[j+1]}best=Math.min(best,s)}
  z^=(d[k]??0)&1;D[i][p]=Math.max(D[i][p],best+D[k+1][z]);S+=d[k]??0;
 }}return Math.min(...D[0]);
}
function cm(a){
 const [d,w]=groups(a,true),n=w.length;let best=Infinity;
 for(let p=0;p<2;p++){
 let parity=[p];for(const x of d)parity.push(parity.at(-1)^(x&1));
 let M=[0];for(let i=n-2;i>=0;i--){const c=Math.max(0,(d[i]-parity[i]-parity[i+1])/2),N=[];
 for(let j=0;j<=w[i];j++){N[j]=0;for(let k=0;k<=Math.min(j,w[i+1]);k++)N[j]=Math.max(N[j],c*k+(M[w[i+1]-k]??0));}M=N;}
 best=Math.min(best,parity.reduce((s,p,i)=>s+p*w[i],0)+2*(M[w[0]]??0))
 }return best;
}
const step=(a,x)=>a.reduce((b,y)=>(b.push(Math.abs(b.at(-1)-y)),b),[x]);
const good=a=>{let r=1;for(let i=a.length-1;i>=0;i--){if(a[i]>r)return false;r+=a[i]}return true};
const cert=(a,fn)=>a.slice(0,-1).every((v,i)=>v<=1+fn(a.slice(i+2)));

const g=[1,2,4,4,4,6,2,10,10,10,8,12];let a=[];
for(const x of g){a=step(a,x);if(!good(a))throw Error("prefix");}
if(a.join()!=="12,4,2,0,2,4,2,2,0,0,0,1")throw Error("edge");
const s=a.slice(2);
if(cm(s)!==9||tile(s,5,false)!==9||tile(s,4,true)!==9||tile(s,5,true)!==11)throw Error("cost");
if(!cert(a,x=>tile(x,5,true)))throw Error("certificate");
for(let x=0;x<=30;x++)if(!good(step(a,x)))throw Error("renewal");
```
