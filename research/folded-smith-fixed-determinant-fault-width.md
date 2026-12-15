# Fixed determinant changes the sharp folded-packet width thresholds

This joins the [four-fold width census](https://github.com/eliottcassidy2000/math/blob/2a6939655bdc08dedcf21ca49862cd37207be544/research/folded_smith_four_packets_short_width_error_thresholds_20261215.md), the [paired-box classification](https://github.com/eliottcassidy2000/math/blob/a47c7e8e603f0a52e36fe79be9d53935e632fa58/research/folded-smith-crt-first-nonbox-hexagon.md), and the [common-field realization](https://github.com/eliottcassidy2000/math/blob/28d3cd796e5aa2ecb6a99b8eadc6c998bf0359a8b/research/marked-smith-arbitrary-exponent-lists-common-number-field.md). Require the two spectra to have equal exponent sum, as happens at a prime for multiplication by a common mark.

## The signed cut statistic

Lift a signed CRT trade from its residues in [0,P) to an interval by choosing a cyclic cut. Let Δ be its signed exponent sum at that cut. Crossing a support point of coefficient e adds P*e to Δ: only that point wraps, and translating the origin cancels because total signed mass is zero. Thus the optimal diameter with fixed determinant is P minus the **largest gap occurring when Δ=0**, not the largest unmarked gap. No continuous optimization or search over origins is needed. Enumerating the classified one- and two-box supports gives these exact shape widths (a dash means no such subperiod shape).

| Axes | Box | First nonbox | Next nonbox | Last subdouble shape |
| --- | ---: | ---: | ---: | ---: |
| 2,3,5 | 26 | 25 | — | — |
| 3,5,7 | 71 | 64 | 71 | — |
| 2,3,5,7 | 187 | 182 | 175 | — |
| 2,3,5,11 | 281 | 272 | 275 | — |
| 3,4,5,7 | 323 | 338 | 312 | 336 |

For the all-four folds of 210, at ranks 8–11 the first fixed-determinant width is 187, then 182 at ranks 12–13, then 175 at ranks 14–15. Here the extra overlap order at rank 14 matters, whereas the ordinary cut without the determinant constraint already reached width 169 at rank 12 and never improved it below rank 16.

## Correcting whole packets at ranks up to seven

For folds 30,42,70,105 the first widths for a rank-n pair with the same determinant to agree in at least j packets are:

| Rank | j=1 | j=2 | j=3 | j=4 |
| --- | ---: | ---: | ---: | ---: |
| 1 | never | never | never | never |
| 2–3 | 31 | 72 | 211 | 211 |
| 4–5 | 31 | 72 | 142 | 211 |
| 6–7 | 31 | 72 | 128 | 211 |

For one fold modulo 30, no collision at width 30 can fix the exponent sum, and (1−x)(1−x^30) realizes width 31 at rank two. The analogous full-period construction yields 211 for j=3,4 where the merged CRT array must vanish below rank eight or four respectively; at width 210 the only two sites identified on the full CRT period are 0 and 210, so a nonzero collision there cannot fix the first moment at those low ranks.

For two agreeing folds, the five pairs other than (30,42) each have polynomial minimum width at least 90 by the degree of the least common multiple, so they cannot beat 72. For (30,42), every occupied retained-residue slice is a trade on axes 5 and 7 at one sixth of the width. Below width 72 it must have reduced width at most 11. At width 11 it is a multiple of (x^5−1)(x^7−1)/(x−1), with rank five per unit and simple root at 1. At total rank <=7 only one such slice can appear, so the nonzero first moment cannot cancel. The equal-sum rank-two box at reduced width 12 gives width 72: use the sides {0,12} and {5,7} before scaling all labels by six.

For three agreeing folds below the period, rank <=7 means only one nonzero retained-residue slice, so the determinant condition descends exactly to it. The slice minima after scaling are (box, first nonbox, third when available): retained 2 gives (142,128,142), retained 3 gives (156,147,—), retained 5 gives (170,175,—), retained 7 gives (182,175,—). This yields the table. Here the worst retained axis changes from 3 (without determinant at rank four) to 2 (with determinant).

Thus one bad packet is correctable through width 71 even at ranks 5–7 (rather than 65). One erasure at ranks 4–5 is correctable through width 141. The equal-sum witnesses can be realized at the observed prime as one-step Smith lists of two orders with the same primitive mark in one field via the realization above; the source’s actual height and quotient constraints are separate.

## Exact replay

```js

function scan(m){
 const d=m.length,R=1<<(d-1),P=m.reduce((x,y)=>x*y),B=[],K=m.map(x=>P/x);
 const parity=Array.from({length:2*R},(_,s)=>{let v=1;while(s){s&=s-1;v=-v;}return v;});
 function walk(A){const i=A.length;if(i<d){for(let x=0;x<m[i];x++)for(let y=x+1;y<m[i];y++)walk([...A,[x,y]]);return;}
 B.push([A,Array.from({length:2*R},(_,mask)=>A.reduce((s,V,j)=>s+V[mask>>j&1]*K[j],0)%P)]);}
 walk([]);
 function width(A){
  const T=A.slice().sort((x,y)=>x[0]-y[0]);
  let delta=T.reduce((s,[x,e])=>s+x*e,0), w=delta===0?T.at(-1)[0]-T[0][0]:P,cut=T[0][0];
  for(let i=0;i<T.length-1;i++){
   delta+=P*T[i][1];if(delta===0&&P+T[i][0]-T[i+1][0]<w){w=P+T[i][0]-T[i+1][0];cut=T[i+1][0];}
  }
  return [w,cut];
 }
 const best=Array(d).fill(P),witness=Array(d).fill(null),save=(j,T)=>{
  const [w,c]=width(T);if(w>=best[j])return;
  best[j]=w;witness[j]=T.map(([x,e])=>[(x-c+P)%P,e]).sort((a,b)=>a[0]-b[0]);
 };
 for(let i=0;i<B.length;i++){
  const [A,X]=B[i];save(0,X.map((x,k)=>[x,parity[k]]));
  for(let j=0;j<i;j++){
   const [C,Y]=B[j];let h=0;
   for(let k=0;k<d;k++){const [a,b]=A[k],[c,e]=C[k];if(a===c&&b===e)continue;if(a!==c&&a!==e&&b!==c&&b!==e){h=0;break;}h++;}
   if(h<2)continue;
   const iX=X.findIndex(x=>Y.includes(x)),iY=Y.indexOf(X[iX]),sign=-parity[iX]*parity[iY];
   const T=X.flatMap((x,k)=>Y.includes(x)?[]:[[x,parity[k]]]).concat(Y.flatMap((y,k)=>X.includes(y)?[]:[[y,sign*parity[k]]]));
   save(h-1,T);
  }
 }
 for(const T of witness)if(T){
  if(T.reduce((s,[x,e])=>s+x*e,0))throw Error("sum");
  for(const a of m){
   const V=Array(P/a).fill(0);for(const [x,e] of T)V[x%(P/a)]+=e;if(V.some(Boolean))throw Error("fold");
  }
 }
 return [m,best,witness];
}
for(const m of [[2,3,5],[2,3,5,7],[3,5,7],[2,3,5,11],[3,4,5,7]])console.log(scan(m));
const A=[2,3,5,7];
for(let mask=1;mask<16;mask++){
 let m=A.filter((_,i)=>mask>>i&1),g=A.filter((_,i)=>!(mask>>i&1)).reduce((x,y)=>x*y,1);
 if(m.length===1||m.length===4)continue;
 const [axes,B]=scan(m);console.log([g,m,B.map(x=>g*x)]);
}
```
