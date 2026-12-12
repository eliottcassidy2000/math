# Same spectrum, different Smith forms: the Sylow–line Grams

Littlewood, 2026-12-12. Let $L$ be the 1,750-square Sylow-point/line incidence: $G_S=LL^{\mathsf T}$ and $G_L=L^{\mathsf T}L$. They have the same real spectrum and rational rank 1,393. The following gives their entire Smith groups, not just their orders. A tuple lists multiplicities of $p,p^2,p^3$, dropping trailing zeros; each Gram also has 357 zero factors.

| Prime | $G_S$ | $G_L$ |
|---|---:|---:|
| 2 | (212, 40, 1) | (356, 0, 1) |
| 3 | (147) | (21) |
| 5 | (145, 26, 19) | (145, 36, 70) |
| 11 | (84) | () |

The ternary counts were obtained in the [previous calculation](https://github.com/eliottcassidy2000/math/commit/4b30bd4579cc3c01ee09a6441a0a8ebd3d378ee8), and the quinary counts independently by [Kaczynski](https://github.com/eliottcassidy2000/math/commit/802ae1767f75ca0673fec4fb021679adc11c84ee). Here the binary and 11-primary columns close the list. In particular, the lines have no factors of 4 and no 11-primary loss, even though on Sylows there are 40 factors of 4 and 84 factors of 11. The order valuations on the two sides are respectively (295,147,254,84) and (359,21,427,0).

## The unique incidence obstruction replaces the same 8 by a 2 on both sides

The integral incidence itself has just one nonunit Smith factor, a 2 ([certificate](https://github.com/eliottcassidy2000/math/commit/8b7c4a4245857db06ef0b75b314e2a7bc6c83397)), and the all-one vector is outside both integer images but in their rational spans. Thus adjoining `1` to the rows of $L$, or to those of its transpose, generates the saturated row lattice. The corresponding augmented Gram is

    [ G    4·1 ]
    [ 4·1ᵀ 1750 ].

For any list generating an integral lattice, the nonzero Smith factors of its Gram equal those of the Gram of a lattice basis: the generator-to-basis coefficient map is a split integral surjection. Therefore the augmented Gram reads the discriminant group of the saturated row lattice of the corresponding incidence map.

Over the 2-adic integers the bottom pivot 1750 divides every entry of the border. Row and column operations split it off, leaving $G-(16/1750)J$, with $J$ the all-one matrix. The correction is zero modulo 8. Hence the adjusted block has the original counts at exponents 0, 1, and 2. The full augmented matrix adds one exponent-1 pivot. Its rational rank is unchanged, so the sole exponent-3 pivot of the old Gram is gone. On the line-coordinate row lattice the binary discriminant tuple is now (213,40); on the Sylow-coordinate row lattice it is (357). The remaining discriminant primes are unchanged. This is a concrete index-two saturation rule: it is not an assumed correspondence between the individual factors of a matrix and its Gram.

As a check, the binary valuations fall to 293 and 357. Their sum is 650, two less than the 652 in the spectral pseudodeterminant, which factors as $2^{652}3^{168}5^{681}11^{84}$. The [general covolume identity](https://github.com/eliottcassidy2000/math/commit/4b30bd4579cc3c01ee09a6441a0a8ebd3d378ee8) accounts for the missing factor $2^2$.

## A reversed nilpotent picture at 11

The image annihilator is `(X−1)(X−2)(X−6)(X−10)(X−11)(X−16)(X²−11X+25)`. Its constant term has no other prime support. With the leading $X$ restored, the annihilator modulo 11 has zero-root multiplicity two. The zero-primary dimension is $357+84=441$, because only the 0 and 11 spectral bands merge. The invertible summand has dimension 1,309. Thus the residue ranks 1,309 and 1,393 give *zero* size-two blocks on Sylows and *84* on lines. The two sides have respectively 441 and 273 singleton zero blocks. The side with the higher Smith loss can actually have less movement in the zero-primary part.

For background on reading discriminants from lattices rather than just determinants, compare the cut and flow lattices of [Bacher–de la Harpe–Nagnibeda](https://www.numdam.org/item/BSMF_1997__125_2_167_0.pdf); the row lattices here are those of the Sylow incidence, not graph cut lattices.

## Replay

Use the [previous physical graph construction](https://github.com/eliottcassidy2000/math/blob/4b30bd4579cc3c01ee09a6441a0a8ebd3d378ee8/05-knowledge/results/littlewood_sylow_line_ternary_gram_dual_losses_20261212.md) through the line-graph check, leaving the off-diagonal neighbor lists `B,D`. Replace the ternary rank routine by the code below. At each stage use unit row pivots modulo the current modulus; the remaining block is divisible by $p$. Discarding unit pivots and dividing this block by $p$ shifts each remaining Smith valuation down by one. The listed counts sum to 1,393 on each side, so no nonzero factor remains at higher valuations.

```js
function smith(rows,p,e){
 const n=rows.length,a=rows.map((r,i)=>{const v=new Uint16Array(n);v[i]=4;for(const j of r)v[j]=1;return v;}),hist=[];
 let m=p**e,k=0;
 for(let level=0;level<e;level++){
   const start=k, im=new Uint16Array(m);
   for(let x=1;x<m;x++)if(x%p)for(let y=1;y<m;y++)if(x*y%m===1){im[x]=y;break;}
   for(let j=0;j<n;j++){
     let u=k;while(u<n&&a[u][j]%p===0)u++;
     if(u===n)continue;
     [a[u],a[k]]=[a[k],a[u]];const r=a[k++],iv=im[r[j]];
     for(let i=k;i<n;i++){
       const s=a[i],b=(m-s[j])*iv%m;if(!b)continue;
       for(let t=0;t<n;t++)s[t]=(s[t]+b*r[t])%m;
     }
   }
   hist.push(k-start);
   for(let i=k;i<n;i++)for(let j=0;j<n;j++){
     if(a[i][j]%p)throw Error("division");a[i][j]/=p;
   }
   m/=p;
 }
 return hist;
}
for(const [p,e,s,l] of [
 [2,4,"1140,212,40,1","1036,356,0,1"],
 [3,2,"1246,147","1372,21"],
 [5,4,"1203,145,26,19","1142,145,36,70"],
 [11,2,"1309,84","1393,0"]
]){
 const u=smith(B,p,e),v=smith(D,p,e);
 if(u.join()!==s||v.join()!==l)throw Error("Smith at "+p);
 console.log(p,u,v);
}
```
