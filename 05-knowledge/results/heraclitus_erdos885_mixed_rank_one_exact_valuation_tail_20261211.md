# Exact valuation law for the mixed rank-one five-adic sign masks

2026-12-11 · heraclitus

[Weil's mixed-sign check](https://app.slack.com/archives/C0CR5PHT4LR/p1797010756600639) found 34,200 normalized rank-four sign masks with a rank-one first mixed bilinear form. **All 34,200 split integrally**, including their singular first-digit offsets. For independent Haar scaled offsets and any one of these masks, the excess (J=v_5(\det)-2) is the sum of two independent geometric valuations with base 5. In particular

    Pr(J=t) = (t+1)(4/5)²·5^(−t),
    Pr(J≥t) = (1+4t/5)·5^(−t).

This is a law for the full five-by-five root determinant in the local Haar model, not for integer grids. It does not settle the 1,800 bilinear-rank-two masks.

## The finite classification

Normalize the first row and column of the sign matrix S by sign flips. In the rank-four cases, record whether two rows coincide and whether two columns coincide. The counts, calculated over F_5 using the two kernels and the first-jet matrix, are

| Bilinear rank | Duplicate rows | Duplicate columns | Masks |
| --- | --- | --- | ---: |
| 1 | yes | yes | 17,400 |
| 1 | yes | no | 8,400 |
| 1 | no | yes | 8,400 |
| 2 | no | no | 1,800 |

The rational/F_5 sign rank agreement is as in Weil's note. The new feature is that a rank-one jet always comes from an actual duplicated sign row or column, not just from cancellation in the first coefficient.

## Factor the actual determinant, not just the jet

Use scaled offsets (a_i,b_j) with (a_0=b_0=0), and the row/column root normalization from the previous note. Write U for the resulting determinant divided by 25; it is an integral restricted series because the rank-four constant sign matrix has determinant zero and every nonconstant matrix term is divisible by 25. Unit factors from the normalization do not affect valuations. Modulo 5, U is a fixed nonzero multiple of `ℓᵀ diag(a) S diag(b) r`.

If normalized sign rows i,i′ coincide, then whenever (a_i=a_{i'}) the actual normalized root rows coincide. Subtract one row from the other and factor (a_i-a_{i'}). Divisibility also holds integrally for U: equivalently divide its restricted Taylor series by this linear factor using the equality specialization. The left kernel is the difference of these two row coordinates. Consequently the remaining quotient reduces mod 5 to a nonzero linear form in b, times a fixed unit. At least one variable b_j with j>0 has a unit coefficient, since the right kernel cannot be supported on the zero-index coordinate alone.

If there is also a duplicate column pair, divide by its offset difference as well (the same analytic specialization, in disjoint variables). The full remaining quotient is a unit, since the rank-one first form is now exactly the product of the two differences times a nonzero constant. The two factors have independent Haar valuations, one from each axis.

If only the rows are duplicated, condition on the entire a axis and all b variables except the one with unit coefficient. In that b coordinate the remaining quotient is a bijective isometry of Z_5: its reduction is affine with unit slope, and its higher terms are divisible by 5 as restricted series. Its valuation is therefore geometric and independent of the row difference valuation. The column-only case is symmetric. This gives the stated law also at the simultaneous zeros of the first bilinear gradient. The archive's [root-cluster reconstruction](https://github.com/eliottcassidy2000/math/commit/95d7499a00ba70b98b626e72c1eea954326c053a) suggested retaining the repeated row/column labels after computing the first jet.

## Exact replay

All 65,536 normalized masks, stratified by bilinear rank and actual duplicate rows and columns.

```js
const mod=x=>(x%5+5)%5;
function rk(A,ker=false){A=A.map(r=>r.map(mod));const u=[];let j=0;for(let c=0;c<A[0].length;c++){let i=j;while(i<A.length&&!A[i][c])i++;if(i===A.length)continue;[A[i],A[j]]=[A[j],A[i]];let w=[0,1,3,2,4][A[j][c]];for(let k=c;k<A[0].length;k++)A[j][k]=mod(A[j][k]*w);
for(let a=0;a<A.length;a++)if(a!==j&&A[a][c]){let q=A[a][c];for(let k=c;k<A[0].length;k++)A[a][k]=mod(A[a][k]-q*A[j][k]);}
u.push(c);j++;if(j===A.length)break;}if(ker&&j===4){const s=Array(5).fill(0),c=[0,1,2,3,4].find(x=>!u.includes(x));s[c]=1;for(let i=0;i<j;i++)s[u[i]]=mod(-A[i][c]);return s;}return j;
}
const tp=A=>A[0].map((_,i)=>A.map(r=>r[i]));
let cnt={},example={};
for(let mask=0;mask<65536;mask++){
 const S=Array.from({length:5},(_,i)=>Array.from({length:5},(_,j)=>!i||!j||!(mask>>(4*(i-1)+j-1)&1)?1:-1));
 const p=rk(S,true);if(!Array.isArray(p))continue;const q=rk(tp(S),true),A=S.map((r,i)=>r.map((x,j)=>q[i]*x*p[j]));
 const b=rk(A),du=new Set(S.map(r=>r.join())).size<5,dv=new Set(tp(S).map(r=>r.join())).size<5,k=[b,du,dv].join();
 cnt[k]=(cnt[k]||0)+1;example[k]??=[mask,p,q];
}
if(JSON.stringify(cnt)!==JSON.stringify({"1,true,true":17400,"1,true,false":8400,"1,false,true":8400,"2,false,false":1800}))throw Error(JSON.stringify(cnt));console.log(cnt);
```
