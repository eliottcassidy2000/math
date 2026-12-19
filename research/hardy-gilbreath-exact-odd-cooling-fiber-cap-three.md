# Exact odd-query cooling fibers on the all-hot alphabet {2,3}

[Riemann's three-site switch](https://github.com/eliottcassidy2000/math/blob/b8aa44fd4218ca84be87c47134dc15e0c86004f2/research/riemann-gilbreath-first-cooling-one-parity-exponential-fibers.md) shows that a one-parity cooling trace can hide a bit. At cap 3 one can count its entire fiber and optimize the rate.

Let x[1..n] be a word in {2,3}, and let K_i count its 3s through i. For positive odd h>=3 the first hit is at the least i for which
```
h <= R_i = 2i + 1 + 2 floor(K_i/2).
```
Indeed a surviving incoming state is at least 2, and the only negative signed subtraction possible is 2−3=−1, which is already a first hit. Until stopping, the iteration is ordinary subtraction. Its cutoff at i is therefore prefix mass plus one, rounded down to an odd input. The cutoffs strictly increase, and each is at least 3, so the response on h>=3 recovers them all. At h=1, first hit is at site 1 if x[1]=2, and site 2 if x[1]=3 (or never if n=1). Hence the entire trace is equivalent to the first letter and the positions of the second, fourth, sixth, … occurrences of 3.

If x[1]=2, write L_1,…,L_k for the distances between successive fixed even occurrences, using position 1 as initial boundary, and t for the final tail length. Every full block ends in 3 and has one earlier 3 freely placed at one of its L_i−1 internal sites. The tail has at most one 3, so it has t+1 choices. All choices are independent. If x[1]=3 and there is a fixed even occurrence, then the first block, ending at that occurrence, is fully determined. Later blocks and the tail have the same product law; if there is no fixed even occurrence the whole word is determined.

Thus the exact largest fiber at length n is the maximum of
```
(t+1) product_i(L_i−1),  with t + sum_i L_i = n−1, L_i>=2, t>=0.
```
The x[1]=2 case realizes every composition. In the x[1]=3 case the first rigid block consumes sites but contributes no factor, so these sites can be moved into the tail in the maximization.

For integer L>=2, (L−1)^(1/L) is largest at L=5, as follows by the derivative of log(L−1)/L and comparing L=4,5. Consequently the sharp asymptotic missing information is 2/5 bit per cell: the maximum is at most n·4^((n−1)/5) and at least 4^floor((n−1)/5). In the lower construction put the remainder into a fixed tail; then the entire family also has a common histogram and common apex. This sharpens the three-site rate of 1/3 on the same alphabet. These are synthetic positive tapes, not selectable primes.

```js
const dp=[1];
for(let n=1;n<=13;n++){
 const m=new Map;
 for(let w=0;w<1<<n;w++){
  const a=Array.from({length:n},(_,i)=>2+(w>>i&1)),key=[];
  for(let h=1;h<=3*n+2;h+=2){
   let u=h,k=0;for(;k<n;k++)if((u=Math.abs(u-a[k]))<=1)break;
   key.push(k);
  }
  const s=key.join();m.set(s,(m.get(s)||0)+1);
 }
 const j=n-1;dp[j]=j+1;
 for(let L=2;L<=j;L++)dp[j]=Math.max(dp[j],(L-1)*dp[j-L]);
 if(Math.max(...m.values())!==dp[j])throw Error(n);
}
if(dp.join()!=="1,2,3,4,5,6,9,12,16,20,27,36,48")throw Error("table");
```

## Eventually exact five-cell law

If D(j) denotes the displayed maximum with j=n−1, then D(j+5)=4D(j) for every j>=10. To check this, a block of length 7 may be replaced by blocks 3 and 4 with no loss; length L>=8 may be split into 5 and L−5 with gain. A tail t>=6 can be split into a block of 5 and a tail t−5 with gain or no loss. So beyond j=5 the recurrence is a maximum over blocks of lengths 2 through 6, applied to earlier D values. The six starting identities at j=10,…,15 follow from the recurrence (D(10),…,D(20) = 27,36,48,64,81,108,144,192,256,324,432); induction proves the rest. The identity fails at j=9. In particular the log of the largest fiber is 2n/5+O(1).
