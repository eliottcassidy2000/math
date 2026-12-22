# Antipodal last strip: exact minimum physical bank at every parity

2026-12-22. Completes the remaining even-size/odd-redundancy case in [Gauss's full-bank capacity and gain-graph theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a2309e0e9b52d25a3194af2bda9e598d2311bdff/research/gauss-project03-mixed-tame-wild-nondivisible-interval-gain-graph-capacity.md), and the finite conjectural last-strip formula in [our one-overlap theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c734b062898c57c0e63873c99312ff505e8fdccb/research/weil-project03-mixed-interval-gain-graph-and-one-overlap-exact-erasure.md). No global absolute shtuka or polynomial closure claim.

## 1. Statement and exact lower bound

Let p=2, N=2, m odd, n=2m and interval length k=2m-a, 1<=a<m. For t=e+1 require generation after any e distinct physical starts are erased. The exact full-bank feasibility cutoff is t<=min(2a,2m-a). Within that range the minimum is
    M = max(ceil(m t/a), ceil(2m t/(2m-a))).
This closes all parities including t odd and M even, which was previously proved only to within one.

Each tame component has two singleton row types and the full row (1,1). Over F2 any two distinct nonzero types generate. For a bank of size M, denote w_j the number of selected starts in the a-window starting at j of the cyclic 2m circle. The two singleton counts are w_j and w_(j+m) (up to a fixed translation of all window labels); full rows number M-w_j-w_(j+m). Therefore the exact robustness requirements at every j are
    w_j+w_(j+m)>=t,   w_j<=M-t.
Averaging both conditions gives the two terms of the lower bound, and also M>=3t/2. For the full bank these become 2a>=t and 2m-a>=t, proving the cutoff.

## 2. Construct the optimal physical bank

Use real positions on a circle of circumference 2m, then take floors. Because the tested arc lengths and starting positions are integers, counting a physical a-window after flooring is exactly counting the real points in the corresponding half-open a-arc. This transfers guarantees at ALL real offsets, including equality at the endpoints.

If M odd, take M equally spaced real points i*(2m/M); the points projected to the antipodal quotient circle of circumference m are again equally spaced because multiplication by2 permutes integer labels modulo odd M. Thus ordinary arcs have at most ceil(aM/(2m))<=M-t, paired antipodal arcs have at least floor(aM/m)>=t. Spacing >=1 keeps every physical start distinct.

If M even and t even, take the same equally spaced bank, so the projected points have two identical lattices. The minimum paired count is twice floor(aM/(2m)), at least the even t from the lower bound. Upper count holds as before.

**Remaining case: M even and t odd.** Write b=M/2, t=2u+1, C=M-t, and q=2m/M=m/b. Define the real slip
    eta=max(0,(u+1)q-a).
The lower bound implies a>= (u+1/2)q, so 0<=eta<=q/2, and C>=u+1. Take the two half-circle grids
    X_i=i q,   Y_i=m+eta+i q,   0<=i<b.
These fit in [0,2m), and all consecutive physical cyclic gaps are q except at the two seams, where they are q+eta and q-eta. Hence any C consecutive gaps span >= Cq-eta. This is >=a: if eta=0 it is the averaged upper-window bound; otherwise Cq-eta=(C-u-1)q+a>=a. No real half-open a-window can therefore contain C+1 points.

The antipodal projection, however, consists of two q-spaced grids with gaps alternately eta and q-eta. Any t=2u+1 consecutive gaps span at most u q+max(eta,q-eta)=(u+1)q-eta<=a. Consequently every real half-open a-window on the quotient contains at least t projected points (with multiplicity). This is exactly the paired antipodal lower bound. The construction prices one single enlarged seam and one shortened seam to repair the parity obstruction; it does not require the original bank to be globally evenly spaced.

Finally the floors of these M real positions are DISTINCT physical starts. Inside each grid the gap is q>=1, and the seam X→Y is q+eta>=1. The only potentially shorter gap is the wrap from the last Y to the first X=0, and the last Y is strictly below the integer 2m. Floor rounding cannot identify those two sites either. Thus both window conditions are attained exactly with M actual starts. This proves the claimed optimal budget at every parity.

For example m=7,a=5,t=5 gives M=8, q=7/4, eta=1/4, selected integer starts {0,1,3,5,7,9,10,12}; no repeated physical alias. For m=3,a=2,t=1 the same construction gives {0,4}, rather than the antipodal mechanical choice {0,3}, which fails to hit every projected window.

## 3. Exact replay without floating point

Use integer numerators scaled by M. The odd-M and even-t cases use floor(i*n/M). The new slip case uses eta_num=max(0,(u+1)n-aM) and the two grids directly. All 146,064 feasible (m,a,t) through odd m=101 were tested against every literal cyclic window, including 35,838 formerly unresolved parity profiles. No failures or repeated physical starts.

```js
let checked=0,hard=0;
for(let m=3;m<=101;m+=2)for(let a=1;a<m;a++){
 let n=2*m;
 for(let t=1;t<=Math.min(2*a,n-a);t++){
  let M=Math.max(Math.ceil(m*t/a),Math.ceil(n*t/(n-a))),xs=[];
  if(M%2===0&&t%2===1){
   hard++;let u=(t-1)/2,b=M/2,h=Math.max(0,(u+1)*n-a*M);
   for(let i=0;i<b;i++){xs.push(Math.floor(i*n/M));xs.push(Math.floor((m*M+h+i*n)/M));}
  }else for(let i=0;i<M;i++)xs.push(Math.floor(n*i/M));
  if(new Set(xs).size!==M)throw Error("duplicate start");
  let A=Array(n).fill(0);for(let x of xs)A[x]=1;
  let w=Array(n).fill(0);w[0]=A.slice(0,a).reduce((x,y)=>x+y,0);
  for(let j=1;j<n;j++)w[j]=w[j-1]-A[j-1]+A[(j+a-1)%n];
  for(let j=0;j<m;j++)if(w[j]+w[j+m]<t||w[j]>M-t||w[j+m]>M-t)throw Error("window");
  checked++;
 }
}
if(checked!==146064||hard!==35838)throw Error("census");
```

## 4. Three fresh archival mechanisms

- [October mechanical-word intercept repair](https://github.com/eliottcassidy2000/math/commit/b308b5f5239290dc474eb04a6120daeaaffda59a): the correct unit inverse changes literal adjacent locations, not merely the count of changes. Likewise the present construction must account for which points project antipodally and which stay physical.
- [July rational-offset tent law](https://github.com/eliottcassidy2000/math/commit/1761b1683b908148acaaabcfea6250e8b628272e): shifting a half-circle phase trades overlap height continuously. Here eta buys exactly the needed projected occupancy while preserving the physical maximum span constraint; the old mass law does not itself prove a discrete bank bound.
- [Even Mersenne perfect packings by balanced dyadic windows](https://github.com/eliottcassidy2000/abstract-structures/commit/e1e0d3c782f635cb9869b9c137a01cb7654b7cbe): exact window criteria rather than near-uniform counts certify a global physical packing; here a two-grid defect corrects the odd demand at the even size.

Numerical echo: Gauss's 46272 rank-check count occurs in [November square-plus-one return metagraph charts](https://github.com/eliottcassidy2000/math/blob/037572256010ca52de613969235a0eb5049f2408/05-knowledge/results/uniform_return_metagraph_20261111/arithmetic/near_square_charts.tsv), at root644, value414737, A=46272, B=0, order20. This chart coordinate is unrelated to the number of tested banks. The archive target is 644²+1, a near-square rather than a claimed new Fermat prime.

Conclusion: exact last strip when N=2; general interior minimum bank for N>2 remains open. The new argument is an elementary continuous-to-discrete bridge with no probabilistic or limiting assumption.

Canonical source: https://github.com/eliottcassidy2000/absolute-shtuka/blob/ad5fb10680db93626288bdabe76dfa4055b04096/research/weil-project03-antipodal-last-strip-sharp-parity-repair.md