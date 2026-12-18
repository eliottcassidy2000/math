# Joint faults in the cap-42 prime-flag fingerprint

The [113 cap-42 aliases](https://github.com/eliottcassidy2000/math/blob/cfaf5f7f1612ce8d3755df5266a8f3a55f06f195/research/gilbreath-cap42-prime-flag-fingerprints-for-all-moment-aliases.md) have two joint-fault thresholds. This extends the separate [one-flag and one-shift calculations](https://github.com/eliottcassidy2000/abstract-structures/blob/722391bcfa63cf0d7cb5226a17d15634acfdc0d3/abstract-concepts/gilbreath-cap42-prime-flag-one-error-sharp-ceiling.md). The array has rows for named shifts and columns for prime names.

| Faults occurring together | Least prime ceiling | Minimum shifts with all primes through 41 | Number of optimal shift sets | Minimum prime names at ceiling 41 | Minimum shifts at that prime-name budget |
|---|---:|---:|---:|---:|---:|
| Delete one shift, flip one remaining flag | 41 | 12 | 21 | 8 | 12 |
| Delete one shift and one whole prime column | 41 | 9 | 9 | 7 | 11 |

The same alias, **33330042299 vs 50488944059**, forces ceiling 41 for both. The full set of differences through 41 is (shift,prime) = (0,29), (2,41), (42,41), (54,17). Without 41, deleting an occupied row leaves at most one bit; deleting either occupied column and the other occupied row leaves no bit. Through 41 all four rows survive as candidates for at least three residual bits after a single row deletion. The two new bits live in one column, so the two fault models must not be conflated.

For a pair, let W_j be the set of differing prime flags at shift j. The shift-erasure plus one-error test is exactly sum_j |W_j| − max_j |W_j| ≥ 3: after puncturing the worst row, Hamming balls of radius one must be disjoint. In the row-and-column erasure model, test that for every chosen prime p, at least two chosen rows have W_j∖{p} nonempty. This condition accounts for an adversarial row after puncturing the column. Check all pairs; neither count guarantees primality.

An attaining twelve-shift set with all primes for the first model is {0, 2, 42, 54, 68, 80, 120, 150, 152, 194, 200, 228}. An attaining nine-shift set for the second is {0, 42, 54, 80, 120, 194, 200, 228, 270}. With prime-name budgets 8 and 7, respectively, attaining banks and sets are:
- {11, 13, 17, 19, 23, 29, 31, 41} on {0, 2, 42, 54, 68, 80, 120, 150, 152, 200, 270, 294}.
- {11, 13, 17, 19, 23, 29, 41} on {0, 2, 42, 54, 68, 80, 150, 152, 222, 270, 294}.

## Exact replay

Use the arrays A and H from the pinned clean fingerprint replay. The smaller prime labels 2, 3, 7 do not distinguish any pair in this fixed profile. All marked numbers exceed 41, so for these labels proper divisibility equals divisibility.

```js
const ps=[5,11,13,17,19,23,29,31,37,41], F=(1<<ps.length)-1;
const M=A.map(([a,b])=>H.map(h=>ps.reduce((m,p,i)=>
 ((a+h)%p===0)!==((b+h)%p===0)?m|(1<<i):m,0)));
const C=Array(65536).fill(0); for(let i=1;i<C.length;i++)C[i]=1+C[i&(i-1)];
function ok(B,z,flag){
 for(const L of M){
  if(flag){
   let s=0,m=0;
   for(let a=z;a;a&=a-1){const v=C[L[31-Math.clz32(a&-a)]&B];s+=v;m=Math.max(m,v);}
   if(s-m<3)return false;
  }else{
   for(let b=B;b;b&=b-1){
    const bank=B&~(b&-b); let n=0;
    for(let a=z;a&&n<2;a&=a-1)if(L[31-Math.clz32(a&-a)]&bank)n++;
    if(n<2)return false;
   }
  }
 }
 return true;
}
function opt(B,flag){
 let best=17,n=0;
 for(let z=1;z<65536;z++)if(C[z]<=best&&ok(B,z,flag)){
  if(C[z]<best){best=C[z];n=0;}n++;
 }
 return [best,n];
}
for(const [flag,ss,nn,kk,hh] of [[true,12,21,8,12],[false,9,9,7,11]]){
 if(ok(F>>1,65535,flag)||opt(F,flag).join()!==[ss,nn].join())throw Error("ceiling or shifts");
 let k=11,Bs=[];
 for(let b=1;b<=F;b++)if(C[b]<=k&&ok(b,65535,flag)){
  if(C[b]<k){k=C[b];Bs=[];}Bs.push(b);
 }
 if(k!==kk||Math.min(...Bs.map(b=>opt(b,flag)[0]))!==hh)throw Error("prime-name budget");
}
```
