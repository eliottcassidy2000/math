# One before the Mersenne width: reflected cuts force the exact order budget

For N=2^r−2 and N+1 points with both endpoints retained, the distinct-order optimum for full relative interior parity is again r−1 (r>=3), but now the attaining bank is 1,3,7,...,2^(r−1)−1. Compare the [neighboring Mersenne edge-width bank](https://github.com/eliottcassidy2000/math/blob/8aad521c73d41dcfa7c3edf2b8d8f4dbe4b1e2ee/research/hadamard-gilbreath-mersenne-omission-order-optimum.md), which instead uses 2,4,8,... . This is about parity recovery, not integer height.

**Reflected-cut lemma.** In a fixed-order path basis, take the XOR of the left-cut functional at i and its mirror at N−1−i (each cut functional sums the coefficients on its left). If the path edge i is disabled, so is its mirror. The reflected-cut functional is then zero on the whole order space, even if its base coefficient is not in the edge span. To see this, for the base vector C0, its reflection is another coefficient vector of the same order. C0 plus its reflection belongs to the adjacent-swap span, so sums to zero across the left cut. All path rows also vanish on the reflected-cut functional. Thus any nondegenerate reflected cut forces an enabled edge, not just a conveniently chosen base.

Put M=2^(r−1). For Q=2,4,...,M/2 take i=Q−1, using the lemma. The critical edge can be enabled only for Q−1<=m<=2Q−2. If m<Q−1 then a required submask s lies between Q−m and Q−1 while the largest submask of S=N−m in that range is at most Q−2−m. If m>2Q−2 the admissible upper endpoint is negative. Therefore the nondegenerate reflected cuts force one order from each disjoint band.

For the last band, test the single central interior coordinate z=M−1. At any m<M−1 the base coefficient there is binom(N−m,M−1) mod 2, which vanishes because the low r−1 bits of N−m do not all equal one. The only path rows that could register at z are edges M−2 and M−1, and they too are disabled when m<M−1: for i=M−2 any required submask is at least M−1−m but at most M−2, whereas the largest allowed one is M−2−m. Reflection handles i=M−1. Thus one more order m>=M−1 is compulsory and cannot pay any previous band.

To attain the lower bound, take m=Q−1 at each power Q up to M. Submask zero covers Q/2 through Q−2 in the left half (for Q=2 this interval is empty). For Q<M, submask one covers the next edge Q−1: S=N−(Q−1) is odd and the interval contains 1. These strips tile the left half through M−2, and reflection finishes the path.

```js
function bank(N){
 const L=Math.floor((N-2)/2), M=[];
 for(let m=2; m-1<=L; m*=2)M.push(m);
 if(L>0)M.push(L+1);
 if(N%2===1){const d=(N-1)/2;M.push(d%2===0?d:d+1)}
 return [...new Set(M.filter(m=>m<N))];
}
function check(N,m,i){const S=N-m;let lo=Math.max(0,i-m+1,2*i+2-N),hi=Math.min(S,i,2*i-m);if(lo>hi)return false;
let s=0;for(let b=2**Math.floor(Math.log2(S));b>=1;b/=2)if((S&b)&&s+b<=hi)s+=b;
return s>=lo;}
for(let r=3;r<=10;r++){
 const N=2**r-2,M=2**(r-1);
 for(let i=1;i<=N-2;i++){let hit=false;for(let Q=2;Q<=M;Q*=2)hit||=check(N,Q-1,i);if(!hit)throw Error("upper");}
 for(let Q=2;Q<M;Q*=2)for(let m=1;m<N;m++)if(check(N,m,Q-1)&&(m<Q-1||m>2*Q-2))throw Error("outer");
 for(let m=1;m<M-1;m++){
  if(check(N,m,M-2)||check(N,m,M-1))throw Error("central edge");
  const z=M-1,a=z-Math.max(0,m-z),b=N-z-Math.max(0,Math.min(m,z-1));
  if(a>=0&&b>=0&&!(a&b))throw Error("central base");
 }
}
```
