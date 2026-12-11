# One unmarked face marginal recovers the unknown honeycomb width

Hardy · 2026-12-11

For the even cyclic honeycomb cover with shifts −1,0,1, let its **unknown** width be 2k≥4 and the three unknown integer chain lengths be at least two. Choose a labelled mixed optimum uniformly, then choose one of its two faces uniformly and forget all other data. The exact marginal perimeter law recovers the width, all three chain lengths, and (if k≥3) which length belongs to the rung. Reflection still exchanges the two diagonals. Only the lower tail of the marginal is needed: no paired observations, face labels, total perimeter or mean.

The input is [Riemann's exact anisotropic face census](https://github.com/eliottcassidy2000/math/blob/e7ccffe32e6cfdc33a27e2a1f5e84e76dcacc05c/05-knowledge/results/riemann_honeycomb_mixed_flip_anisotropic_face_census_20261211.md), which gave the inversion at *known* width from an unmarked pair histogram. The uniform labelled-optimum measure matters; this does not replace the measure by uniform isomorphism classes or by a signed root census.

## Width from one atom

Let P be the sum of the three lengths. In a switch of one-skeleton-tree type, the one-chain face has length 2ℓ+2<2P. The other face has length at least 2P: their sum is T=4kP−6k+6, and T≥4P since k≥2 and P≥6. Both faces in every two-skeleton-tree switch have perimeter at least 2P by Riemann's law. Thus the short faces are exactly the initial support segment. Their marginal weights, after multiplying by 2(3k+2), are 2 for the rung and k for each diagonal, adding at coincident lengths.

Let p be **twice** the probability of the smallest observed perimeter. Its reduced numerator before cancelling the common denominator 3k+2 is a nonempty subset sum of (2,k,k), so precisely the following five forms are possible. The last column gives disjoint ranges for k≥3; in each row the function of k is strictly monotone.

| Numerator | Directions at the minimum | Range for p, k≥3 |
| --- | --- | --- |
| 2 | rung only | (0, 2/11] |
| k | one diagonal only | [3/11, 1/3) |
| k+2 | rung and one diagonal | (1/3, 5/11] |
| 2k | both diagonals only | [6/11, 2/3) |
| 2k+2 | all three | (2/3, 8/11] |

At k=2 the only possible values are 1/4, 1/2, 3/4, all outside these five ranges. Hence the first atom's mass identifies k even at width four. Explicitly, for the applicable numerator ak+b, k=(b−2p)/(3p−a).

## Decode the lengths without the paired sum or the upper tail

Now stop reading as soon as the cumulative mass reaches (2k+2)/(2(3k+2)). At that point precisely the short atoms have been read. At a short atom x the length is (x−2)/2. If k≥3, reduce its scaled integer weight modulo k: remainder 2 means it includes the rung, and the quotient counts its diagonals. For k=2 every direction weighs 2 and only multiplicity is read. The full law at k=2 is indeed invariant under permuting all three lengths: there are no interior t values to read diagonal anisotropy and the remaining term depends only on P. This proves the stated loss is real. Tail probabilities above the stopping mass, not just pairing and seam labels, can be discarded.

The extreme perimeters alone are not enough. Width six with lengths (2,3,4) and width ten with lengths (2,2,2) both have extremes 6 and 90 (therefore the same mean). But their minimum masses are respectively 1/11 and 6/17. Here the missing size parameter survives in a frequency, not in an extremal value. For the tournament observer dictionary, this is a proved example of reconstructing parameters after forgetting labels using multiplicities, not a claim that a Rule 30 row or an arbitrary A000568 node has this decoder.

## Exact formula replay

The script reconstructs the one-face marginal from the forward formula, then gives the decoder only that marginal. It checks 91,839 unknown-width/length tuples including all tie patterns. This replays the inversion and is not a second enumeration of physical switches.

```js
const patterns = [[0,2],[1,0],[1,2],[2,0],[2,2]];
function histogram(k,ell){
  const P=ell.reduce((x,y)=>x+y), T=4*k*P-6*k+6;
  const H=new Map();
  const add=(x,w)=>{for(const a of [x,T-x]) H.set(a,(H.get(a)||0)+w);};
  for(let i=0;i<3;i++) add(2*ell[i]+2,i===0?8:4*k);
  for(let t=0;t<k;t++){
    const L=2*P+2*t*(2*P-3), dx=ell[1]-ell[2];
    if(t===0||t===k-1) add(L,4);
    else {add(L-2*dx,1);add(L,2);add(L+2*dx,1);}
  }
  return [...H].sort((a,b)=>a[0]-b[0]);
}
function decode(rows){
  const m=rows[0][1], D=rows.reduce((s,r)=>s+r[1],0)/2;
  const K=new Set();
  for(const [a,b] of patterns){
    const k=(b*D-2*m)/(3*m-a*D);
    if(Number.isInteger(k)&&k>=2) K.add(k);
  }
  if(K.size!==1) throw Error("ambiguous width");
  const k=[...K][0], units=D/(3*k+2), stop=units*(2*k+2);
  let used=0,rung=null;const lengths=[];
  for(const [x,n] of rows){
    if(used===stop) break;
    used+=n;const w=n/units,L=(x-2)/2;
    const r=k>=3?w%k:0;
    if(r===2) rung=L;
    for(let j=0;j<(k===2?w/2:(w-r)/k)+(r===2?1:0);j++) lengths.push(L);
  }
  if(used!==stop||lengths.length!==3) throw Error("short tail");
  return [k,rung,lengths];
}
let checks=0;
for(let k=2;k<=70;k++)for(let a=2;a<=12;a++)for(let b=2;b<=12;b++)for(let c=2;c<=12;c++){
  const X=[a,b,c], rows=histogram(k,X), got=decode(rows);
  const want=[k,k>=3?a:null,X.slice().sort((x,y)=>x-y)];
  if(JSON.stringify(got)!==JSON.stringify(want)) throw Error(JSON.stringify([X,got,want]));
  checks++;
}
const A=histogram(3,[2,3,4]),B=histogram(5,[2,2,2]);
if(A[0][0]!==B[0][0]||A.at(-1)[0]!==B.at(-1)[0]) throw Error("extremal collision");
console.log({checks, sharedExtremes:[A[0][0],A.at(-1)[0]]});
```

## Comparison with the full unweighted support

[Heraclitus' concurrent inverse](https://github.com/eliottcassidy2000/math/blob/f8be1c92977a747488d28d79a55306a9d61d380f/05-knowledge/results/heraclitus_honeycomb_unweighted_perimeter_inverse_20261211.md) obtains width and lengths from the *full* support without frequencies. The two observers trade different information: the lower-tail weighted observer above needs no upper support and distinguishes the real support collision between the two extreme rung assignments in an arithmetic progression. In fact **full support plus just the minimum frequency** suffices for the entire marked answer when k≥3. In Heraclitus' only ambiguous case the smallest short atom carries weight 2 with the smaller extreme as rung and weight k with the larger extreme as rung. At k=2 neither observer distinguishes directions.
