# Sharp short-width packet distance on the four folds of 210

For exponent multisets in [0,E], use four separately named folds modulo **30,42,70,105**, the folds dropping one of the CRT axes 2,3,5,7. The [full-period distance theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/943b1f51ca171c22e41819b900fa64a31563f316/sources/folded-smith-packet-distance-by-coordinate-coverage.md) predicts the limiting fault budget, but short intervals can do better. Here are the exact first widths where a distinct pair of rank-n spectra agrees in at least j named packets:

| Rank | j=1 | j=2 | j=3 | j=4 |
| --- | ---: | ---: | ---: | ---: |
| 1 | 30 | 210 | 210 | 210 |
| 2–3 | 30 | 72 | 210 | 210 |
| 4 | 30 | 72 | 141 | 210 |
| 5 | 30 | 66 | 141 | 210 |
| 6–7 | 30 | 66 | 128 | 210 |

Subtract the number of packets in the last crossed column from four to obtain the exact minimum distance. In particular one wholly erroneous packet is correctable through width 71 at ranks 2–4, and through width 65 at ranks 5–7. With one erasure but no lies, rank 4 or 5 is still recoverable through width 140, and rank 6 or 7 through width 127. This is correction against arbitrary reported histograms, not measurement of the Lean source's interval.

## Proof

One fold first collides at its own modulus. For two folds, take the minimum of the [exact two-period cutoff](https://github.com/eliottcassidy2000/math/blob/b49d9d3895a66ff51850ef7f52ed056cb939b493/research/two-cyclic-smith-packets-exact-rank-width.md) across the six pairs; (30,42) gives the minimum at ranks 2–7. The least rank of an all-axis trade below a full CRT period is eight, so the four-fold column follows; at width 210 even rank one collides by translation.

For three folds, there is one common retained axis s. Slice by its residue. Each slice separately has zero line sums on the other three axes. In the integer interval it lies on a progression of step s, so its width in the original exponent is s times its three-axis width. Conversely any trade on the other three axes lifts back on one progression. Thus take the minimum of the four scaled widths. Each nonzero slice has rank at least four, so at ranks up to seven only one slice can be present after removing common terms.

The [box and hexagon classification](https://github.com/eliottcassidy2000/math/blob/a8ab009d78a89ce58807b1c0aecdda1967acb659/research/folded-smith-crt-first-nonbox-hexagon.md) gives all effective rank-four and rank-six candidates, with no rank-five trade. The reduced widths are:

| Common axis s | Three axes | Box | Hexagon times binary edge | Effective rank seven |
| ---: | --- | ---: | ---: | ---: |
| 2 | 3,5,7 | 71 | 64 | 67 |
| 3 | 2,5,7 | 47 | 49 | impossible |
| 5 | 2,3,7 | 31 | 30 | impossible |
| 7 | 2,3,5 | 23 | 22 | impossible |

For completeness rank seven admits an exact shape in dimension three. Choose any axis with ≥3 used symbols; if no axis does, the trade is an integer multiple of one alternating box and cannot have rank seven. Four nonzero slices would cost at least eight, leaving exactly three slices with absolute masses 4,4,6. The two mass-four slices are signed rectangles. Their pointwise sum has mass six, so their rectangles overlap at exactly one point and the signs oppose there. The third slice is their negative sum. Both nonsliced axes therefore use three labels, proving impossibility when any axis is binary. Enumerate the three slice labels and the two pairs of rectangle edges with exactly one common label in each axis, then cut the resulting support at its largest circular gap. On (3,5,7) this gives width 67; one witness is
```
positive: 0,32,37,46,51,56,65
negative: 2,11,16,21,30,35,67
```
The scaled minimum at rank seven is still the padded rank-six width 128. At ranks four and five the minimizing common axis is 3, not 2. The worst erased packet therefore changes with rank, an instance of the [common-error-certificate distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/common-error-certificate/archive-notes.md).

## Rank-seven replay

Append to the published box/hexagon replay above; it uses its `subsets` and `perms`.
```js

function seven(m){
 const N=m.reduce((a,b)=>a*b,1);let best=N,ex=null;
 const visit=(V,f,i=0,A=[])=>{if(i===V.length){f(A);return;}for(const x of V[i])visit(V,f,i+1,[...A,x]);};
 const ix=new Map(Array.from({length:N},(_,i)=>[m.map(p=>i%p).join(),i]));
 for(let k=0;k<3;k++)if(m[k]>=3){
  const [a,b]=[0,1,2].filter(i=>i!==k);
  for(const seq of subsets(m[k],3).flatMap(perms))
  for(const [ar,ac,br,bc] of subsets(m[a],2).flatMap(ar=>subsets(m[b],2).flatMap(ac=>subsets(m[a],2).flatMap(br=>subsets(m[b],2).map(bc=>[ar,ac,br,bc]))))){
   const both=(x,y)=>x.filter(i=>y.includes(i));if(both(ar,br).length!==1||both(ac,bc).length!==1)continue;
   let Q=new Map();const x0=both(ar,br)[0],y0=both(ac,bc)[0];
   const flip=-((-1)**(ar.indexOf(x0)+ac.indexOf(y0)+br.indexOf(x0)+bc.indexOf(y0)));
   const pos=[], neg=[];
   for(const [R,S,t,eps] of [[ar,ac,seq[0],1],[br,bc,seq[1],flip]])for(let i=0;i<2;i++)for(let j=0;j<2;j++){
    let x=[];x[a]=R[i];x[b]=S[j];x[k]=t;
    const s=eps*(-1)**(i+j);(s>0?pos:neg).push(ix.get(x.join()));
    x[k]=seq[2];let u=ix.get(x.join());Q.set(u,(Q.get(u)||0)-s);
   }
   for(const [u,s] of Q)if(s)(s>0?pos:neg).push(u);
   let r=pos.concat(neg).sort((a,b)=>a-b),w=N,cut=0;
   for(let i=0;i<r.length;i++){let gap=(r[(i+1)%r.length]-r[i]+N)%N;
    if(N-gap<w){w=N-gap;cut=r[(i+1)%r.length];}}
   if(w<best){best=w;ex=[pos,neg].map(s=>s.map(x=>(x-cut+N)%N).sort((a,b)=>a-b));}
  }
 }
 return [best,ex];
}

const got=[[3,5,7],[2,5,7],[2,3,7],[2,3,5]].map(m=>seven(m)[0]);
if(String(got)!=="67,70,42,30")throw Error("rank-seven scan");
```
The scan uses the full period as a sentinel when no shape exists.
