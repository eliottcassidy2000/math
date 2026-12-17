# The shortest admissible two-gap overlap has physical span 4q+2K_s

In the marked maximal-overlap model, two five-half-gap windows start three places apart, agree in their first two and last gaps and their sums, and have corresponding top entries congruent modulo q=2^s. Require both unsigned left edges to have a strictly positive first drop at distinct depths >=2, and require the entire unsigned valuation triangles to agree (v_2(0)=infinity). Use simultaneous admissibility of the **nine** points in the combined tape, not separate admissibility of its two six-point windows.

For every s>=5 the exact least physical span is **4q+2K_s**, where the table depends on s modulo 12. All minimal tapes have the form
`
(a,b,q+t,a,b,t,q+a,b).
`

| s mod 12 | K_s | All minimizing (a,b,t) |
|---|---:|---|
| 0, 4, 8 | 40 | (3,9,2) |
| 1 | 35 | (1,8,4) |
| 2, 6, 10 | 57 | (2,15,3), (3,8,12) |
| 3, 7, 11 | 39 | (1,6,9) |
| 5, 9 | 30 | (1,3,9) |

This extends the [two-gap-overlap construction](https://github.com/eliottcassidy2000/math/blob/4aae3828dd828b30e397e149210be68c5b35006b/research/gilbreath-maximal-overlap-five-gap-first-drop-controls.md) and the [short-span arithmetic refinement](https://github.com/eliottcassidy2000/math/blob/9de76548dcf53329d85295bb8e1391090a166a40/research/gilbreath-overlap-short-span-exact-two-valuation-shifts.md). The latter multiplied the short tape by 3 and used selected dyadic precisions; optimizing over jointly admissible tapes instead gives a leading physical coefficient of 4, not 12, in every residue class. Dropping only admissibility, the exact minimum is 4q+38, uniquely given by (1,2,5), the unscaled peer witness. This is an exact sieve optimum, not a claim that the offsets occur among consecutive primes.

## Why the enumeration is finite and global in this model

The anchors, equal sums and top congruences write the combined tape as
`
(a,b,c,a,b,c+delta,a-delta,b),   q divides delta.
`
If delta=0 the two windows are identical and cannot give different first-drop depths. The first positive drop is not at depth one; positivity of the gaps and |b-a|>=a give b>=2a. The sum of the eight half-gaps is **3a+3b+2c** (the seventh term contributes the third a); the published example's span used this count even though the general formula in its discussion omitted that a.

If delta>0, then a>=q+1, b>=2q+2, so the half-span is at least 9q+11. If delta<=-2q, then c>=2q+1, so the half-span is at least 4q+11. For q>=32 these bounds exceed 2q+57, attained or improved by the table. Thus any minimum uses delta=-q and c=q+t with K=3a+3b+2t<=57.

For these bounded (a,b,t), consider each top entry as A q+B. Each fold is an absolute difference of two entries. By induction through at most four folds, the intercept has absolute value at most 16*28=448; intercept differences have absolute value at most 896. For q>=1024 this fixes every branch sign and comparison for the marked left edges. A nonzero intercept has valuation smaller than s, so its entry has that same valuation; if the intercept vanishes the nonzero entry has valuation s+v_2(A). Zero is handled separately. Thus the valuation equalities stabilize, not merely the left-edge order. For joint admissibility, the full offsets are twice the half-gap prefix sums. Modulo 2 they coincide; for p>=11 there are only nine offsets. The remaining p=3,5,7 read q through powers of 2 of periods 2,4,3 respectively, so the admissible test depends only on s modulo 12. The replay covers all 12 classes s=10..21 plus the five smaller s.

At the first q=32 the minimum span is 188 and one offset set is (0,2,8,90,92,98,116,182,188). At p=3,5,7 it occupies 2,4,5 residues respectively. This checks the joint marked wheel; it imposes no unconditional prime-occurrence conclusion.

## Exact replay

```js
function triangle(row){const T=[row];while(row.length>1){row=row.slice(1).map((v,i)=>Math.abs(v-row[i]));T.push(row);}return T}
function first(T){for(let j=1;j<T.length;j++)if(T[j][0]<T[j-1][0])return T[j][0]>0?j:-j;return 0;}
function v2(x){if(!x)return Infinity;let k=0;while(x%2===0){k++;x/=2;}return k}
function check(q,a,b,t,prime){const W=[a,b,q+t,a,b,t,q+a,b],L=triangle(W.slice(0,5)),R=triangle(W.slice(3));const x=first(L),y=first(R);if(x<2||y<2||x===y||!L.every((row,i)=>row.every((v,j)=>v2(v)===v2(R[i][j]))))return false;if(!prime)return true;const P=[0];for(const g of W)P.push(P.at(-1)+2*g);return [3,5,7].every(p=>new Set(P.map(z=>z%p)).size<p)}
function minimum(s,prime){let best=58,ans=[];for(let a=1;9*a+2<=57;a++)for(let b=2*a;3*a+3*b+2<=57;b++)for(let t=1;3*a+3*b+2*t<=57;t++){const k=3*a+3*b+2*t;if(k<=best&&check(2**s,a,b,t,prime)){if(k<best){best=k;ans=[];}ans.push([a,b,t]);}}return [best,ans];}
const K=[40,35,57,39,40,30,57,39,40,30,57,39];
const M=[[[3,9,2]],[[1,8,4]],[[2,15,3],[3,8,12]],[[1,6,9]],[[3,9,2]],[[1,3,9]],
         [[2,15,3],[3,8,12]],[[1,6,9]],[[3,9,2]],[[1,3,9]],[[2,15,3],[3,8,12]],[[1,6,9]]];
for(let s=5;s<=21;s++){
 if(JSON.stringify(minimum(s,true))!==JSON.stringify([K[s%12],M[s%12]]))throw Error("sieve "+s);
 if(JSON.stringify(minimum(s,false))!==JSON.stringify([19,[[1,2,5]]]))throw Error("unsigned "+s);
}
```
