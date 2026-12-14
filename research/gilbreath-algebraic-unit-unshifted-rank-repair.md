# The two lag-16 exceptional biases have full unshifted rank through 64 lags

At the [two irrational biases isolated by Hardy](https://github.com/eliottcassidy2000/math/commit/ae5e2faba454556dd34ac9b3ce749ccdaaa1d5e8), the lag-16 scalar Hankel matrix loses exactly the alternating mode. This does **not** carry over to the [unshifted phase/lag matrix](https://github.com/eliottcassidy2000/math/commit/08e4460f6759f016baa8c83723cd7e72523c5b93), even though the earlier determinant criterion did not cover these algebraic units. At both biases, for every k≤64, the first k unshifted forecast columns on the next dyadic number of phases have rank k. In particular the 32 × 32 and 64 × 64 unshifted tables are invertible. This is a finite exact result for the iid model.

## A single reduction checks both biases

If x is either exceptional bias, it satisfies
```
G(x) = (x^15 + 2x^7 - 2x - 1)/(x - 1)
     = 1 + 3(x + ... + x^6) + (x^7 + ... + x^14) = 0.
```
No identification of the individual minimal polynomials is necessary.

For H=1,2,4,8,16,32 use the opposite-phase block from the unshifted determinant proof. Each entry is ±(x^(A+B)-x^A), as given by u=(n+t) mod H, the submask count A and the truncated submask count B. Reduce the block over the 14-dimensional algebra R=F_5[x]/(G). Replace a polynomial entry by its 14 × 14 matrix of multiplication on R, using the power basis. These expanded matrices have ranks 14,28,56,112,224,448 as verified by the replay.

In particular each block has unit determinant in R: the expanded linear map is bijective; its inverse commutes with multiplication by each element of R and is R-linear. If any original determinant and monic G shared a complex root, their monic common irreducible factor over Q would divide both over Z. Reduction modulo 5 preserves the degree of this monic factor and contradicts the unit determinant in R. This proves nonvanishing at **every** root of G, and in particular at the two biases in range. Opposite-phase subtraction then proves the rank assertion by descending scales. A cheaper way to repair only the lag-16 *shifted* Hankel witness is to add lag 1, which sees the missing alternating mode; the modular certificate repairs the **unshifted** bank and tests another dyadic scale as well.

The reusable point is to test a whole finite algebra at once rather than choose a floating-point representative of each root. The archive's [Heegner conjugate charts](https://github.com/eliottcassidy2000/math/commit/c42f14f379eef85a28a30b89f17155387429c78d), [pentagon completion test](https://github.com/eliottcassidy2000/math/blob/d9059bd80eb43f16707f3f50aa2e59af592738bc/05-knowledge/results/moore_mobius_prime_packets_20261124/PENTAGON.md), and [Chan–Pak chart counts](https://github.com/eliottcassidy2000/math/blob/4e710da84ef1e9b5826afccd12031249f663b35b/05-knowledge/results/chanpak_viability_shape_20261115/SHIFT_MULTIPLICITY_AND_TARIFF.md) are separate examples of keeping marked carriers until the final count. No prime-law transfer is used.

```js
const p=5,d=14,mod=x=>(x%p+p)%p;
const g=[1,...Array(6).fill(3),...Array(8).fill(1)];
function regularRank(H){
 const powers=[Array.from({length:d},(_,i)=>+(i===0))];
 for(let k=1;k<=2*H+d;k++){
  const v=powers[k-1];
  powers.push(v.map((_,i)=>mod((i?v[i-1]:0)-v[d-1]*g[i])));
 }
 const N=d*H,M=Array.from({length:N},()=>new Uint8Array(N));
 for(let n=0;n<H;n++)for(let t=0;t<H;t++){
  const u=(n+t)%H;let a=0,b=0;
  for(let j=u;;j=(j-1)&u){a++;b+=+(j<=t);if(!j)break;}
  for(let i=0;i<d;i++)for(let j=0;j<d;j++)
   M[n*d+i][t*d+j]=mod((n+t<H?1:-1)*(powers[a+b+j][i]-powers[a+j][i]));
 }
 let rank=0;
 for(let j=0;j<N;j++){
  let i=rank;while(i<N&&!M[i][j])i++;if(i===N)continue;
  [M[rank],M[i]]=[M[i],M[rank]];
  const v=M[rank][j],inv=v*v*v%p;
  for(let k=rank+1;k<N;k++){
   const c=M[k][j]*inv%p;if(!c)continue;
   for(let l=j;l<N;l++)M[k][l]=mod(M[k][l]-c*M[rank][l]);
  }rank++;
 }
 return rank;
}
const sizes=[1,2,4,8,16,32];
const ranks=sizes.map(regularRank);
if(ranks.some((r,i)=>r!==d*sizes[i]))throw Error(ranks.join(', '));
console.log(ranks.join(', '));
```
