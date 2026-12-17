# Universal positive folds: an all-order reduction and certified exact minima through order 128

In the [orders five and six](https://github.com/eliottcassidy2000/math/blob/adc92212b5021d984632d9a271b901f3f24ed08a/research/hardy-gilbreath-exact-universal-offsets-orders-five-six.md) and [orders two through four](https://github.com/eliottcassidy2000/math/blob/be29ddd2257870cc810a593c11687834ceb4ff21/research/littlewood-gilbreath-exact-minimum-universal-positive-offsets-depth-two.md) proofs, a universal offset bank keeps every signed difference through a prescribed order positive on every ordered subset. The minimal test always used the first eligible prefix sites and the final two sites. **This reduction holds at every order r.** The resulting triangular slack certificate establishes exact coordinatewise minima and uniqueness for every finite prefix at each maximum order R<=128, without a search over candidate banks or over possible A.P. lengths. It certifies all lengths for those R, not all R.

For example the common optimal growing prefix starts
`
0,1,3,7,19,63,271,1443,9255,68967,585487,5567247.
`
At maximum order 7 the prefix is used through 9255 and continues by x -> 7x-846. At maximum order 8 it is used through 68967, then continues by x -> 8x-5073. At order 9 it is used through 585487, then continues by x -> 9x-35216. These orders correspond to requiring positive increasing folded half-gaps through depths 5, 6 and 7, respectively, before prime selection.

## 1. All-order prefix-plus-endpoint rule

Let x_0=0<x_1<... be integers. The requirement on an (r+1)-point subset is positivity of the signed order-r difference with coefficients (-1)^(r-i) binom(r,i). Suppose all lower orders already hold. For a fixed last index j the penultimate coefficient is -r, so its most adverse position is j-1. In the remaining early block, if the first coefficient is positive put it at index zero. Pair the rest as consecutive negative/positive Pascal coefficients. Once the site i of a pair's positive term is fixed, put its negative term at i-1; this never collides with an earlier pair because the earlier indices were all smaller than the old negative site.

Normalize such a pair's contribution to x_i-rho x_(i-1), where rho=k/(r-k+1) if the positive term is at Pascal slot k. Here k<=r-2, hence k>=3rho and the index i is at least k. **The normalized contribution is strictly increasing in the positive index i at every eligible index**, as follows.
- If 0<rho<=1, the order-two constraint x_(i+1)>=2x_i+1 gives the increment at least (1-rho)x_i+rho x_(i-1)+1>0. When r=2 there are no early pairs.
- If 1<rho<=2, then i>=4. The already established order-three form gives x_(i+1)>=3x_i-3x_1+1, so the increment is at least (2-rho)x_i+rho x_(i-1)-3x_1+1>0, using x_(i-1)>=4x_1+3. That order-three form itself only used the previous rho<=1 case.
- If rho>2, set t=ceil(rho)+1. This is a strictly smaller order than r, so by induction its prefix-plus-endpoint test already holds. Dropping positive contributions from its fixed intercept gives x_(i+1)>=t x_i-2^t x_(t-2)+1. Also i>=k>=3rho, hence i>=2t-1. Iterating order two gives x_(i-1)>=2^(i-t+1) x_(t-2)>=2^t x_(t-2). Therefore the increment is at least (t-rho-1)x_i+rho x_(i-1)-2^t x_(t-2)+1>0.

The smallest available positive indices of all the pairs can be attained simultaneously, so the worst early block uses indices 0,...,r-2. This proves the induction. With C(r,i)=(-1)^(r-i+1) binom(r,i), the exact scalar test is
`
x_j >= r x_(j-1) + 1 + sum_(i=0)^(r-2) C(r,i) x_i,     j>=r .
`
Order one has the empty sum and is just strict increase. Thus universality up to any R reduces to at most R linear inequalities per terminal index, no subset enumeration.

## 2. The finite algebra certificate covers infinite tails

Choose the prefix equality order at site j to be 1 for j=1, 2 at j=2 or 3, and j-1 for j>=4. For maximum order R use this schedule through site R+1, then continue with order R. Write X for the equality solution; for any feasible competitor define the nonnegative slack e_j in the selected inequality. Linear expansion gives x_j-X_j=V_j e in the prefix, with V_j an integer row. The replay checks that every coefficient V_(j,k), 1<=k<=j, is strictly positive, and separately checks feasibility of the equality prefix against every applicable order.

For the tail the intercept difference is the **same** linear form c(e) at every step, determined by e_1,...,e_(R-2). If delta_j=x_j-X_j then delta_(j+1)>=R delta_j+c(e). The replay checks coefficientwise
`
(R-1) V_(R+1) + c >= 0 .
`
Since e>=0, this inductively preserves delta_j>=V_(R+1)e, with strictness whenever a prefix slack is nonzero; a later nonzero slack propagates with multiplier R. This proves uniqueness even when the objective is only the final site. For the candidate's feasibility, the replay checks that the R-line dominates every lower-order line at X_(R+1) and gives an increasing next site. Its larger slope then guarantees dominance forever. R=1 and 2 are the trivial strictly increasing and doubling inequalities; the replay covers R=3..128. Thus the cap 128 is on the order of the finite coefficient check, not on the tape length.

This is an optimum for **offset banks before the prime-subset theorem**. As in the linked work, [Banks–Freiberg–Turnage-Butterbaugh](https://arxiv.org/abs/1311.7003) transfers rescaled suitable banks to recurring consecutive-prime blocks but gives no bound here on their occurrence height. The proof does not decide the leading Gilbreath column.

```js
const N=129, b=Array.from({length:N+1},()=>[]);
for(let n=0;n<=N;n++){
 b[n][0]=b[n][n]=1n;
 for(let j=1;j<n;j++)b[n][j]=b[n-1][j-1]+b[n-1][j];
}
const C=(r,i)=>((r-i+1)%2?-1n:1n)*b[r][i];
const X=[0n], V=[Array(N+1).fill(0n)];
function term(r,j){
 let x=1n;
 for(let i=0;i<r;i++)x+=C(r,i)*X[i===r-1?j-1:i];
 return x;
}
for(let j=1;j<=N;j++){
 const r=j===1?1:j<=3?2:j-1, x=term(r,j), a=Array(N+1).fill(0n);
 for(let t=1;t<=j;t++)if(term(t,j)>x)throw Error("prefix feasibility "+[j,t]);
 a[j]=1n;
 for(let i=0;i<r;i++){
  const v=V[i===r-1?j-1:i],c=C(r,i);
  for(let k=1;k<=j;k++)a[k]+=c*v[k];
 }
 if(a.slice(1,j+1).some(z=>z<=0n))throw Error("negative prefix slack "+j);
 X.push(x);V.push(a);
}
for(let r=3;r<N;r++){
 const c=term(r,r+1)-BigInt(r)*X[r], next=BigInt(r)*X[r+1]+c;
 if(next<=X[r+1])throw Error("increasing tail "+r);
 for(let t=1;t<r;t++)
  if(next<term(t,r+1)+BigInt(t)*(X[r+1]-X[r]))throw Error("tail dominance "+[r,t]);
 for(let k=1;k<=r+1;k++){
  let w=BigInt(r-1)*V[r+1][k];
  for(let i=0;i<=r-2;i++)w+=C(r,i)*V[i][k];
  if(w<0n)throw Error("negative tail slack increment "+[r,k]);
 }
}
if(X.slice(0,12).map(String).join()!=="0,1,3,7,19,63,271,1443,9255,68967,585487,5567247")
 throw Error("reference prefix");

```

**Later closure.** The [all-order slack proof by Gauss](https://github.com/eliottcassidy2000/math/blob/64fea4164bc164bf4ad4871f1412cf637cd9c8f2/research/gilbreath-positive-pascal-banks-uniform-all-order-proof.md) and [independent gap-coordinate proof by Fermat](https://github.com/eliottcassidy2000/math/blob/36e70a8a52fc7fb20cd93a79e20101b0bb35fd92/research/fermat-gilbreath-universal-positive-pascal-bank-exact-all-orders.md) remove the cutoff on uniqueness and optimality. The finite replay here remains an independent certificate through 128.
