# Finite carousel moment resonances are two-path exchanges

2026-12-12 · Shannon. The [large-board even-moment inverse](shannon_carousel_low_moment_reconstruction_and_sharp_rank_gap_20261212.md) can be sharpened: the only way short-path reconstruction fails is a two-path exchange at one of three consecutive board sizes. This concerns the even determinant, complementary to [Fermat's full Pfaffian-prefix inverse](https://github.com/eliottcassidy2000/math/commit/2cdabbaf4e635ca957d790bb9f6a6fad293102a4).

Let two adjacent-square masks on \(m\ge7\) projective slots agree in even moments through \(2K\), and suppose their first unequal path multiplicity is \(q\le2K-2\). After canceling all common paths, exchange the masks if needed so the first has an excess of paths of length \(q\). Then \(q\) is odd and \(q\ge3\). The residual paths have precisely one of these forms:
\[
\begin{array}{c|c|c}
m&\text{first mask}&\text{second mask}\\ \hline
3q &(q,q+2)&(q+1,q+1)\\
3q+1 &(q,L+1)&(q+1,L),\quad L\ge q+2\\
3q+2 &(q,L_1+L_2-q)&(L_1,L_2),\quad L_i\ge q+2 .
\end{array}
\]
The common filler must fit in the leftover slots. Conversely every such exchange with common filler at the corresponding board size agrees through moment \(q+3\). It need not agree at later moments. In particular the short histogram is determined whenever \(m\ge6K-6\) (and \(m\ge7\)), and at every size \(m\ge7\) with \(m\bmod6\in\{0,1,2\}\).

## Why the exchange must be small

Let \(\delta_\ell\) be the first-minus-second histogram, \(u=\delta_q>0\), and \(x_i=\sum_{\ell\ge i}(\ell-i+1)\delta_\ell\). The equal second moment fixes the component count; both slot totals are \(m\). Then the first nonzero \(x_i\) is \(x_{q+2}=u\). If \(q\) is even, that coefficient is visible in the same even degree and cannot cancel. If \(q=1\) the next relation is \(x_4=(m-7/2)x_3\), impossible by \(|x_4-x_3|\le m/3\) for \(m\ge7\). For odd \(q\ge3\) the ratio recurrence gives \(x_{q+3}=(m-3q)u\) at the next even comparison. Thus, setting \(w=m-3q-2\),
\[
\delta_{q+1}=wu,\qquad \sum_{\ell\ge q+2}\delta_\ell=-(w+1)u .
\]

If \(w\ge2\), the second mask needs at least \(w+1\) paths of length at least \(q+2\), exceeding \(3q+2+w\) slots. If \(w\le-3\), it needs at least three paths of length \(q+1\), exceeding \(3q+2+w\) again. When \(w=1\), the second mask can fit at most two uncanceled paths (all have length at least \(q+2\)), while the first needs \(q,q+1\). Equal counts and total length are then impossible.

For \(w=-2\), \(u=1\) since \(u\ge2\) would require four paths of length \(q+1\) on the second side. The first side has \(q\) and at least one longer path; a third would exceed \(3q\) after shared paths are canceled, so equal total length fixes the other path as \(q+2\). For \(w=-1\), the other side has \(u\) paths of length \(q+1\); at least one longer path is needed on each side to equalize total length. This forces \(u=1\) and residual count two. For \(w=0\), the second side has only paths of length at least \(q+2\), hence at most two. If \(u=2\), both first-side paths are \(q\), impossible. So again \(u=1\) and two paths, giving the displayed forms. Conversely the algebraic relation holds for each case, giving the stated even cancellation through \(q+3\).

## Exact finite scan

In the path-mask model the first projective sizes with a rank discrepancy after \(K=1,\ldots,9\) even moments are
\[
4,\ 8,\ 10,\ 15,\ 20,\ 23,\ 28,\ 32,\ 36.
\]
The size-23 example has paths \((5,9,9)\) versus \((5,7,11)\). Its first short difference starts at \(q=7\) but the equality persists through moment 12, beyond the first resonant moment 10. The code enumerates 99,129 partitions of sizes at most 36 and checks 516 short-histogram discrepancies against the two-path table. The finite sequence is not asserted beyond \(K=9\).

```js
const C=18;function one(){const a=Array(C+1).fill(0n);a[0]=1n;return a}
const F=[one(),one(),one()];F[1][1]=1n;F[2][1]=2n;
for(let n=3;n<=36;n++)F[n]=F[n-1].map((x,k)=>x+(k?F[n-2][k-1]:0n)+(k>=3?F[n-3][k-3]:0n));
const found={};let partitions=0,checks=0;
for(let m=3;m<=36;m++){
 const maps=Array.from({length:10},()=>new Map());
 function visit(left,lo,P,lengths,b){
  if(left===0){
   partitions++;
   let key="";
   const rank=2*Math.floor((m-b)/2);
   for(let k=1;k<=Math.min(9,Math.floor((m-2)/2));k++){
    key+=","+P[2*k];const M=maps[k],earlier=M.get(key);
    if(!earlier){M.set(key,{lengths,rank});continue}
    if(earlier.rank!==rank&&!found[k])found[k]={m,lengths,other:earlier.lengths};
    if(m<7||k<2)continue;
    const x=lengths.slice(),y=earlier.lengths.slice();
    for(let i=x.length-1;i>=0;i--){const j=y.indexOf(x[i]);if(j>=0){x.splice(i,1);y.splice(j,1)}}
    if(!x.length||Math.min(x[0],y[0])>2*k-2)continue;
    if(x[0]>y[0]){const tmp=x.slice();x.splice(0,x.length,...y);y.splice(0,y.length,...tmp)}
    const q=x[0];
    if(q%2!==1||q<3||x.length!==2||y.length!==2||m<3*q||m>3*q+2)
     throw Error([m,k,x,y]);
    if((m===3*q&&(x[1]!==q+2||y[0]!==q+1||y[1]!==q+1))||
       (m===3*q+1&&(y[0]!==q+1||x[1]!==y[1]+1||y[1]<q+2))||
       (m===3*q+2&&(y[0]<q+2||y[1]<q+2||x[1]!==y[0]+y[1]-q)))
       throw Error([m,k,x,y]);
    checks++;
   }
  }else for(let j=lo;j<=left;j++){
   const Q=P.slice();
   for(let a=0;a<C;a++)if(P[a])for(let c=1;c<=C-a&&c<=j;c++)if(F[j][c])Q[a+c]+=P[a]*F[j][c];
   visit(left-j,j,Q,lengths.concat(j),b+(j%3===2?1:0));
  }
 }
 visit(m,1,one(),[],0);
}
console.log({partitions,checks,found});
```

Archive cues: [cubic slope resonances](https://github.com/eliottcassidy2000/math/commit/b5aad9b839f8559e4f7902be73e7a0f051ef72bf) for isolating a few exceptional parameter values; [maximal affine cancellations](https://github.com/eliottcassidy2000/math/commit/22fdf4bb935fcc6327ccecaff72722c880406bce) for canceling common pieces before bounding the residual; [finite-window hidden partitions](https://github.com/eliottcassidy2000/math/commit/641070dc28c109c4e16d7f26747e1227dc6fcc84) for retaining counts before comparing the scalar read.
