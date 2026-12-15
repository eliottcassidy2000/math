# Pell rather than Fibonacci suffices for a dominant gap to follow Pascal support

The [shared-donor Rule 90 lemma](https://github.com/eliottcassidy2000/each-problem/commit/154295ae203e82868f3d0b3b18349d095f687ceb) asks when a single nonnegative height H contributes linearly, with slope one exactly on its Pascal support, through d absolute-difference folds with every other raw height bounded by M. Its Fibonacci upper bound can be reduced by keeping one fact about the support: **an even Pascal row has no adjacent ones**.

Let P₀=0, P₁=1, P_(j+2)=2P_(j+1)+P_j be the Pell numbers. A sufficient condition is
```
H ≥ M·2P_j             for d=2j,
H ≥ M·(P_(j+1)+P_j)    for d=2j+1.
```
The multipliers begin 0,1,2,3,4,7,10,17,24. They grow as (1+√2)^(d/2), strictly slower than the Fibonacci bound asymptotically. The claim is sufficient, not optimal, and is for a supplied bound M, not for all prime gaps. It applies to the same finite one-donor absolute-difference model.

## Proof

Through depth t call cells on the donor's binary Pascal support live. Bound their values by the representation H−a, 0≤a≤A_t M; all dead cells are independent of H and lie in [0,B_t M]. Start at A₀=0 and B₀=1. If H≥(A_t+B_t)M, comparing one live and one dead subtracts the dead height, so the new live debt is at most (A_t+B_t)M. Two dead cells give another dead height at most B_t M. Comparing two live cells cancels H, leaving a dead height equal to the difference of their debts and therefore at most A_t M.

Pascal support at row t is the coefficient set of (1+x)^t mod 2, up to reversal and translation with truncation at edges. For even t, (1+x)^t is a polynomial in x², so two live cells cannot be adjacent. Thus use
```
A_(t+1)=A_t+B_t,
B_(t+1)=B_t                  if t is even,
B_(t+1)=max(A_t,B_t)          if t is odd.
```
At odd t≥1, A_t≥B_t. Over each even/odd pair the bounds transform (A,B) to (A+2B,A+B), whose characteristic polynomial is λ²−2λ−1. These initial data give A_(2j)=2P_j and A_(2j+1)=P_(j+1)+P_j. Since A_t is nondecreasing, H≥A_d M supplies every earlier comparison. It retains an affine live height and the exact characteristic-two address through every fold, even when the two comparison values tie at the threshold.

At dyadic depths the usual separated live exits still carry a common H; a cold interval alone does not license combining different possible H on its two sides. Compare the [actual shared-donor cold seam](https://github.com/eliottcassidy2000/math/blob/aeed785921320371fe9b6070b93eb4a44b40b795/research/gilbreath-248-shared-raw-gap-cold-reset-and-stepped-guard.md). The Pell factor comes from alternating two upper-bound updates, not from a proved relation to the square-sum Pell equation.

## Replay at the stated threshold

```js
const P=[0n,1n];
for(let j=2;j<=60;j++)P.push(2n*P.at(-1)+P.at(-2));
const debt=d=>d%2?P[(d+1)/2]+P[(d-1)/2]:2n*P[d/2];
const step=x=>x.slice(1).map((v,i)=>v>=x[i]?v-x[i]:x[i]-v);
function verify(x,j,M,dep){
 const H=debt(dep)*M,A=x.slice(),B=x.slice(), tol=x.map((_,i)=>+(i===j));
 A[j]=H;B[j]=H+1n;
 let a=A,b=B,p=tol;
 for(let t=0;t<=dep;t++,a=step(a),b=step(b),p=p.slice(1).map((v,i)=>v^p[i])){
  for(let i=0;i<a.length;i++)if(b[i]-a[i]!==BigInt(p[i]))throw Error([t,i]);
 }
}
for(let n=2;n<=10;n++)for(let j=0;j<n;j++)for(let k=0;k<(1<<(n-1));k++){
 let v=k,x=Array.from({length:n},(_,i)=>i===j?0n:BigInt(v&1 && 1));
 for(let i=0;i<n;i++)if(i!==j){x[i]=BigInt(v&1);v>>=1;}
 verify(x,j,1n,n-1);
}
```
