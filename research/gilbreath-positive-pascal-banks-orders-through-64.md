# Universal positive Pascal banks through order 64

Continue [the exact orders five and six](https://github.com/eliottcassidy2000/math/blob/adc92212b5021d984632d9a271b901f3f24ed08a/research/hardy-gilbreath-exact-universal-offsets-orders-five-six.md). For each maximum signed difference order R=2,…,64, an exact finite certificate determines the unique minimum final span for **every** prefix length. This is an offset-bank theorem before prime selection, not a claim about consecutive primes. The replay is finite in R, not an all-order theorem.

Let c(r,k)=(-1)^(r-k) binom(r,k). The requirement on increasing integer sites starting at 0 is that each signed Pascal test on r+1 sites is at least one, for 1≤r≤R. Define J(r,j)=(0,…,r−2,j−1) for r≥2 and J(1,j)=(j−1). Set x_0=0. At j=2 take r_j=2; otherwise take r_j=min(R,max(1,j−1)). Construct x_j=1−Σ_k c(r_j,k) x_(J(r_j,j)[k]). This gives 0,1,3,7,19,63,271,1443,9255,… until the respective top order has come into play. The affine recurrence thereafter has slope R and constant b_R=1−Σ_(k=0)^(R−2) c(R,k)x_k. For R=7 it is 7x−846, and for R=8 it is 8x−5073.

## Feasibility from adjacent pairs

To minimize the signed test at endpoint x_j, move its final negative entry to j−1. Among the remaining r−1 entries, if there is a leading positive coefficient move it to index 0; then pair each negative entry with the next positive entry. For any placement of the positive entries, its preceding negative entry may be moved right up to the previous site. For a pair occupying coefficient slots k−1,k, the resulting cost f(i)=c(r,k)x_i+c(r,k−1)x_(i−1) increases strictly for i≥k. The replay checks this by adjacent increments up to i=R+1. After that point the successive gaps of x scale by exactly R, so each pair increment scales by R as well. Therefore every pair can be put at its earliest available two sites, proving that J attains the minimum. The replay checks all J tests up to j=R+2. Later the affine threshold difference for order R versus each order r has slope R−r≥0 in x_(j−1), so no lower-order test can overtake it.

## Minimality from the inverse slack matrix

For an arbitrary feasible y, put a fresh nonnegative slack s_j on the single selected row J(r_j,j). The resulting lower-triangular system with unit diagonal gives y−x=W s. The replay checks every coefficient in row j at columns 1,…,j is strictly positive up to j=R+2. From there, the anchored negative/positive prefix term in the recurrence depends only on columns h≤R−2. For each old column h≤R+1, the first tail increment W[R+2,h]−W[R+1,h] is nonnegative and succeeding increments scale by R. For a new column h≥R+2 the coefficient starts at 1 and then scales by R at each subsequent row, with no anchored adjustment. So all lower-triangular coefficients are strictly positive forever. This gives coordinatewise minimality and uniqueness of the full prefix even when optimizing only the last coordinate. Checking greedy feasibility by itself would not prove this.

## Exact replay (JavaScript with BigInt)

```js
function c(n,k){let v=1n;for(let j=1;j<=k;j++)v=v*BigInt(n-j+1)/BigInt(j);return v}
function solve(R,log=false){let N=R+3,x=[0n],W=[Array(N).fill(0n)];function co(r,k){return c(r,k)*(k%2==r%2?1n:-1n)} 
function row(r,j){return r===1?[j-1]:[...Array(r-1).keys(),j-1]}
function threshold(r,j){return 1n-row(r,j).reduce((s,i,k)=>s+co(r,k)*x[i],0n)}
for(let j=1;j<N;j++){let r=Math.min(R,Math.max(1,j-1));if(j===2&&R>=2)r=2;const J=row(r,j);x.push(threshold(r,j));W[j]=Array.from({length:N},(_,h)=>(h===j?1n:0n)-J.reduce((s,i,k)=>s+co(r,k)*W[i][h],0n));if(W[j].slice(1,j+1).some(t=>t<=0n))return [R,"slack",j,W[j].slice(1,j+1).map(String)];}
if(W[R+2].slice(1,R+2).some((t,h)=>t<W[R+1][h+1]))return [R,"tail"];
for(let r=2;r<=R;r++)for(let k=(r%2===0?2:1);k<r-1;k+=2)for(let i=k;i<=R+1;i++){let z=co(r,k)*(x[i+1]-x[i])+co(r,k-1)*(x[i]-x[i-1]);if(z<=0n)return[R,"pair",r,k,i,String(z)];}
for(let j=1;j<N;j++)for(let r=1;r<=Math.min(R,j);r++)if(x[j]<threshold(r,j))return[R,"feas",r,j,String(x[j]),String(threshold(r,j))];
return log?[R,x.map(String),String(x[R+2]-BigInt(R)*x[R+1])]:[R,"ok"];}
for(let r=2;r<=64;r++){const a=solve(r);if(a[1]!=="ok")throw Error(JSON.stringify(a))}
console.log(solve(7,true),solve(8,true));
```
