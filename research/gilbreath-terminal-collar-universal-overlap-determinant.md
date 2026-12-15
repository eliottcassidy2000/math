# One overlap matrix certifies every anchored phase

Continue [the terminal collar rank obstruction](https://github.com/eliottcassidy2000/math/commit/553ccdf342bafe22a2dbc7088467ec8948597472). Its original rank replay separately checked all P possible origin phases. The following certificate removes that loop and also works for arbitrary independent left/right choices on each named column.

Write b_i for the actual prime-3 half-gap parity. For R consecutive starting blocks form the R-by-2P binary matrix

    O(i,j)=b_(iP+j),    0≤i<R, 0≤j<2P.

If its columns are independent, then for every phase 0≤a<P, the width-P aligned matrix is independent: it is literally the consecutive submatrix of columns a,…,a+P−1 of O. Further, any map choosing one read from each matched pair (j,j+P), independently for j=0,…,P−1, gives an independent P-column bank. So the same exact certificate allows a nonuniform per-column shift, without declaring those shifts fair or random. In the proof of the collar theorem we use only the true consecutive phases, so the finite-pulse rank factor and integer-ancestry conclusions are unchanged.

## Actual-prime replay

Use exact odd sieve primes starting at 3. Replaying powers 512,1024,2048 gives full rank of O. R in the table counts all allocated rows; the following column tells where elimination already achieved the full rank. D is a sufficient depth, including the entire allocated terminal input to the computation.

| P | R | Full rank reached at row count | rank | D |
|---:|---:|---:|---:|---:|
| 512 | 1056 | 1030 | 1024 | 541,184 |
| 1024 | 2080 | 2048 | 2048 | 2,130,944 |
| 2048 | 4128 | 4100 | 4096 | 8,456,192 |

The largest computation uses primes only through 150,221,173. For any hypothetical first failure at depth d≥8,456,192 and any row e<2048 in its marked terminal cone, the number of odd entries is at least ceil((2048−e−(h mod 2))/2). In row 32 this is **1008**, regardless of the final height's parity. An odd first failure at any total toll cannot enter its final even plateau before row **2048**. This is a permanent necessary condition from a finite anchored rank check, not a claim that a wall was exhaustively checked to that depth or that later mixed collars cannot exist.

Inputs and provenance: [quadratic Pascal pulses](https://github.com/eliottcassidy2000/abstract-structures/commit/2c961d4605ece7858f09e3c84f76cbeda4bb06ef) keep the endpoint; [the splitting-line Ferrers lattice](https://github.com/eliottcassidy2000/math/commit/ae4e2ec9af10d3b81e886074413d53d1af2cfe88) keeps both aligned charts; [Plotkin blue code / digit degree](https://github.com/eliottcassidy2000/math/commit/fc13beb056250016c9307348a367fbf45060d47f) motivates certifying simultaneous readings before taking a quotient.

```js
const check = (P,R)=>{
const N=(R+1)*P, mx=Math.ceil((N+2)*(Math.log(N+2)+Math.log(Math.log(N+2))+2));
const C=new Uint8Array(Math.floor(mx/2)+1),B=new Uint8Array(N);
for(let n=3;n*n<=mx;n+=2)if(!C[n>>1])for(let q=n*n;q<=mx;q+=2*n)C[q>>1]=1;
let prev=3,w=0;
for(let p=5;p<=mx&&w<N;p+=2)if(!C[p>>1]){B[w++]=((p-prev)/2)&1;prev=p;}
if(w!==N)throw Error("short sieve");
const piv=Array(2*P).fill(0n);let rank=0;
for(let i=0;i<R;i++){
 let row=0n;
 for(let j=2*P-1;j>=0;j--)row=(row<<1n)|BigInt(B[i*P+j]);
 while(row){const j=row.toString(2).length-1;if(piv[j])row^=piv[j];else{piv[j]=row;rank++;break;}}
 if(rank===2*P)return[P,N,R,i+1,rank,prev];
}
return[P,N,R,R,rank,prev];
};
for(const P of [512,1024,2048])console.log(check(P,2*P+32));
```
