# The logarithmic omission-order bank is sharp on Mersenne widths

For N=2^r−1, r>=3, exactly r−1 distinct positive omission orders are required to recover all N−2 relative interior parity bits. This lower bound allows **every** coefficient report at any selected order, including the extra base report, not merely the adjacent-swap reports in the [dyadic bank](https://github.com/eliottcassidy2000/math/blob/38ce9683739050ec95b4bccf6a541e846afaf4e4/research/hadamard-gilbreath-dyadic-order-bank-full-interior-parity.md).

For each power Q=2,4,...,2^(r−1), use the cut just before the last Q points (including the fixed right endpoint). A bank spanning all relative interior parity must have at least one report with odd support on each such suffix. The fixed-order path basis has adjacent edges and one base coefficient (omit the first m interior points).

* The edge crossing this cut is at i=N−Q, reflected to i=Q−1. If m<Q, its submask condition requires s>=Q−m and s<=Q−1. But S=N−m has low Q-mask Q−1−m, so no such submask exists. If m>2Q−2, the reflected interval has negative upper endpoint. Thus the path can cross only for Q<=m<=2Q−2.
* For noncentral Q<2^(r−1), every suffix index z is greater than N/2+1/2. For z<=m, the base's second transposed index N+1−2z is negative, hence the coefficient is zero. For z>m it is the parity of binom(S,z). When m>=Q this is zero on the whole suffix because z>S. When m<Q its suffix sum counts submasks of the lowest bits Q−1−m of S: by binomial symmetry, S−z runs over 0,...,Q−1−m. The count is odd exactly when m=Q−1.
* For the central Q=2^(r−1), the same binomial argument applies for m<Q and excludes m<Q−1. No stronger upper restriction on m is needed there.

Consequently the r−1 tests need an order from each disjoint range [Q−1,2Q−2], with the last range allowed to extend to N−1. No cancellation of base reports between other orders can help: the suffix is a linear test and is zero on each such report individually.

Conversely use m=2,4,...,2^(r−1). The submask zero gives the adjacent dyadic strips to the left of the central edge and reflection gives the right strips. For central i=Q−1 choose m=Q and s=1 (S=Q−1), which satisfies the interval condition since Q>=4. This spans every adjacent edge. The N=3 boundary has rank 1 from the m=1 base alone.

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
for(let r=3;r<=11;r++){
 const N=2**r-1, Q0=2**(r-1);
 for(let i=1;i<=N-2;i++){let ok=false;for(let m=2;m<=Q0;m*=2)ok||=check(N,m,i);if(!ok)throw Error("upper");}
 for(let Q=2;Q<=Q0;Q*=2)for(let m=1;m<N;m++){
   let hit=check(N,m,N-Q),b=0;
   for(let z=N-Q+1;z<=N;z++){let a=z-Math.max(0,m-z),c=N-z-Math.max(0,Math.min(m,z-1));if(a>=0&&c>=0&&!(a&c))b^=1;}
   if((hit||b)&&(m<Q-1||Q<Q0&&m>2*Q-2))throw Error("cut lower");
 }
}
```
