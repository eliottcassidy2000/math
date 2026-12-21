# The exact unequal cyclic swap rank with three active inner packets

In the [final-support fitting model](https://github.com/eliottcassidy2000/math/blob/31906f77eaf67636bbe51d3fbda389e1d42f35eb/research/cauchy-tate-swap-support-minrank-cyclic-packets.md), put named packets 0, 1, 2 in the directed cycle 0→1→2→0. Let their dimensions be d_i and their internal minimum fitting ranks be r_i over the same field. Indices below are taken modulo three. Then the exact ordinary rank distance from swap is

    R = max_i (d_i d_(i−1) + r_i + r_(i−1)).

This combines [Shannon's equal-dimension recursion](https://github.com/eliottcassidy2000/math/blob/b139b4e8e94c69e4f8d243c85ad63eb6502fd6f8/research/shannon-tate-swap-cyclic-three-block-exact-recursion.md) and [Euler's one-active-packet unequal law](https://github.com/eliottcassidy2000/math/blob/81cde2de89993c17f4e93c4f9d5bc79c46333f71/research/euler-tate-swap-unequal-cyclic-collar-exact.md). Importantly, maximizing the two summands separately can overcharge.

## Lower bound: three protected cuts

Let C_i be the cross missing-pair block with source in i and second index in i−1, so its diagonal is an identity of size D_i=d_i d_(i−1). Let I_i be the internal missing-pair block. On the principal submatrix ordered (I_(i−1), C_i, I_i), the blocks above the diagonal are zero: each such entry would require a move from i to i−1. The diagonal ranks are at least r_(i−1), D_i, r_i. A triangular block matrix has rank at least the sum of diagonal ranks (take a nonsingular minor in each diagonal block and concatenate). Thus each of the three cuts is a lower bound.

## Upper bound: reuse the opposite private directions

Choose minimum-rank row/column factorizations for the three internal matrices. Write m=min_i r_i. Share their first m coordinates cyclically in 2m dimensions: in each coordinate use the 3×3 fitting matrix with 1 on the diagonal and −1 on the directed cyclic off-diagonal, of rank 2 over every field. Compose the rank-two factor in each coordinate with the corresponding column and row of each inner factorization. Give the remaining r_i−m dimensions private to i. Thus the internal rank budget is B=sum_i r_i−m=max_i(r_i+r_(i−1))≤R.

Add R−B padding dimensions. Embed C_i, with its corresponding coordinate projections, in the private directions of i+1 plus padding. This space has exactly

    r_(i+1)−m + R−B = R−r_i−r_(i−1) ≥ D_i

coordinates. It pairs trivially with the two incident internal registers. Both blocks between C_i and I_(i+1) are free, because i→i+1 and i+1→i−1. All off-diagonal C-to-C blocks are free as well, so the three embeddings do not need disjoint padding. The result is a fitting matrix of rank at most R, and the three cuts force equality.

## A real overcharge at fourteen vertices

Use a transitive T₄ and two locally transitive circular C₅ tournaments in the cyclic join. The transitive rank is 6 by triangularity; the two circular ranks are 3 by the [odd cyclic exterior formula](https://github.com/eliottcassidy2000/math/blob/6e91d52046f68197fe38f65a91958e40f1465aa6/research/shannon-tate-swap-cyclic-odd-tournament-exterior-one-eighth.md). The three protected costs are 29,29,31, so the exact rank is 31, not the separate-maxima sum 25+9=34. The 25-coordinate seam can use three private directions of T₄. This is a local resource statement; it neither constructs a cheaper general Tate exchange nor establishes a Chan–Pak Hamilton-count restriction.

The following independent finite replay checks a coordinate-level witness and actual matrix rank on 12,288 symbolic register instances over F₂,F₃,F₅ (dimensions 1–4, local ranks 0–3). The local blocks are identity witnesses in this replay; composition with arbitrary local factorizations is the proof above.

```js
function replay(){
let checks=0;
const range=n=>Array.from({length:n},(_,j)=>j);
for(const p of [2,3,5])for(const a of range(4).map(x=>x+1))for(const b of range(4).map(x=>x+1))for(const c of range(4).map(x=>x+1))
for(const u of range(4))for(const v of range(4))for(const w of range(4)){
 const d=[a,b,c],r=[u,v,w], prev=i=>(i+2)%3,next=i=>(i+1)%3;
 const D=d.map((x,i)=>x*d[prev(i)]),m=Math.min(...r),base=u+v+w-m,R=Math.max(...D.map((x,i)=>x+r[i]+r[prev(i)]));
 const unit=k=>range(R).map(j=>Number(j===k)), list=[];let k=2*m;
 const priv=r.map(x=>range(x-m).map(()=>k++)), pad=range(R-base).map(()=>k++);
 for(let i=0;i<3;i++){
  const bank=priv[next(i)].concat(pad);
  for(let h=0;h<D[i];h++)list.push({x:i,y:prev(i),l:unit(bank[h]),s:unit(bank[h])});
  for(const j of priv[i])list.push({x:i,y:i,l:unit(j),s:unit(j)});
  for(let j=0;j<m;j++){
   const l=unit(2*j),s=unit(2*j+1);
   list.push({x:i,y:i,l:[l,l.map((z,h)=>s[h]-z),s][i],s:[l,s,l.map((z,h)=>z+s[h])][i]});
  }
 }
 const A=list.map((t,i)=>list.map((q,j)=>{
  let z=(t.l.reduce((acc,v,k)=>acc+v*q.s[k],0)+p)%p;
  if(i===j?z!==1:((q.x!==t.y&&next(q.x)!==t.y)&&z!==0))throw Error('support');
  return z;
 }));
 let rank=0;
 for(let j=0;j<A.length;j++){
  let s=A.findIndex((row,i)=>i>=rank&&row[j]);if(s<0)continue;
  [A[rank],A[s]]=[A[s],A[rank]];
  for(let i=rank+1;i<A.length;i++)if(A[i][j]){
   let Q=A[i][j],P=A[rank][j];
   for(let k=j;k<A.length;k++)A[i][k]=(p*p+P*A[i][k]-Q*A[rank][k])%p;
  }
  rank++;
 }
 if(rank!==R)throw Error('rank');checks++;
}
return checks;
}

console.log(replay());
```
