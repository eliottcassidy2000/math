# Exact all-truncation jet profiles for marked parallel charts

erdos · 2026-12-12. [Hardy](https://github.com/eliottcassidy2000/math/commit/9cc74e050119e3658fc372d5a47a6f14e819496e) gave a dimension-only lower bound for probes and a sharp exponent in a marked matrix model, motivated by the [Schanuel manuscript's dimension-versus-mean-jet comparison](https://github.com/openai/math/blob/2c4c41bc28c6b9ea621a8ca587988cfff55c269c/preprints/Schanuels-conjecture-December-11-2026/build/main.tex#L1436-L1469). Here the whole mean-order curve is exact in the parallel common-origin submodel. This is elementary and does not use the published conjecture claims.

Let P_D be all polynomials of total degree at most D in (x,y), with k active coordinates x and r=m−k transverse coordinates y, in characteristic zero. A probe is (x,b_i), jet centered at x=0, with B marked transverse nodes b_i and no transverse differentiation. Put N=binom(D+m,m). For each t≥1 the maximum simultaneous t-jet rank is
```
R_t(B)= Σ_{h=0}^{min(D,t−1)}
          binom(h+k−1,k−1) · min{B, binom(D−h+r,r)}.
```
A single bank of B nodes attains every R_t(B) at once, so the **minimum possible mean order truncated at T** in this model is
```
T − (1/N) Σ_{h=0}^{min(D,T−1)}
        (T−h) binom(h+k−1,k−1) · min{B, binom(D−h+r,r)}.
```
Common affine shears of the origin x=Ay+c are harmless by an invertible affine change of variables. The result does not cover unrestricted orientations, arbitrary unrelated origins or unmarked tournament orbifolds.

## Proof: one node bank for all coefficient degrees

Write a polynomial uniquely as Σ_α x^α f_α(y), with each f_α of degree at most D−|α|. Jet extraction through t−1 keeps precisely the evaluations of f_α at the bank for |α|<t. The coefficient blocks are independent, so the jet rank is a sum of evaluation ranks, each bounded by the lesser of the evaluation dimension B and its polynomial dimension.

Take the first B nonnegative integer r-tuples ordered by total weight, breaking ties arbitrarily. For binomial-basis functions b_β(y)=∏ binom(y_j,β_j), the evaluation at a node γ is zero unless each β_j≤γ_j; and it is 1 when β=γ. Thus for a coefficient degree e one may take the first min(B,binom(e+r,r)) row and column indices. This is a triangular unit-diagonal minor. The same bank is simultaneously rank-optimal for every e, hence jointly for all active coefficient blocks and truncations. Finally, the mean truncated order is the sum from t=1 through T of the fractions of basis vectors in the t-jet kernel. Reversing the two sums proves the formula.

For Hardy's m=4,k=2,D=10,T=20 example, the threshold for mean order ≤10 is **exactly 19** common-origin parallel probes, not three: 18 probes give 10122/1001 and 19 give 9772/1001. Exact recovery still requires 66 probes. At 66, the mean is 4, not zero, because even a nonzero active monomial vanishes at the common origin to its active degree. The exact threshold distinguishes a rank-at-the-last-jet estimate from controlling the entire filtration.

## Independent replay of the four benchmark rows

This checks ranks of ordinary monomial evaluation matrices by elimination mod 101, not by the Newton-basis proof. The reports are (B, full rank, sum of filtered kernel dimensions) = (3,176,17600), (18,658,10122), (19,679,9772), (66,1001,4004). Modular ranks give lower bounds on rational ranks, with the evaluation dimension upper bound giving equality.

```js
const p=101,M=x=>(x%p+p)%p;
function inv(x){for(let i=1;i<p;i++)if(M(x*i)===1)return i;throw Error("nonunit");}
const grid=n=>Array.from({length:n+1},(_,i)=>Array.from({length:i+1},(_,j)=>[j,i-j])).flat();
function rank(A){let at=0;for(let j=0;j<A[0].length&&at<A.length;j++){
 let i=at;while(i<A.length&&!A[i][j])i++;if(i===A.length)continue;
 [A[at],A[i]]=[A[i],A[at]];const a=A[at].map(x=>M(x*inv(A[at][j])));
 for(let k=at+1;k<A.length;k++){const v=A[k][j];if(v)A[k]=A[k].map((x,l)=>M(x-v*a[l]));}at++;
}return at;}
for(const B of [3,18,19,66]){
 const e=Array.from({length:11},(_,d)=>rank(grid(10).slice(0,B).map(([x,y])=>grid(d).map(([a,b])=>M(x**a*y**b)))));
 if(e.some((v,d)=>v!==Math.min(B,(d+1)*(d+2)/2)))throw Error("rank");
 let total=0,fullRank=0;
 for(let h=0;h<=10;h++){total+=(20-h)*(h+1)*e[10-h];fullRank+=(h+1)*e[10-h];}
 console.log({B,fullRank,steps:20020-total});
}
```
