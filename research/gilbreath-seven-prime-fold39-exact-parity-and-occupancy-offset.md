# Exact seventh-order Rule-90 shadow of the fold-39 wheel census

For the 7# wheel with seven distinct added primes q≥107, the *parity* of the fold-39 half-gap is known exactly, without enumerating the 3,018,791,952 seven-deletion masks. Let e_j be elementary symmetric in 1/(q−1), conditional on the anchor surviving. The odd-half-gap density is
```
1/3 + 4e1 − (248/3)e2 + 1710e3 − (385304/3)e4
    + 21597334e5 − (9193695728/3)e6 + 365514842270e7.
```
This is a parity census, not a full magnitude census or a statement about the actual-prime wall.

Let X_j be the surviving sites measured in half-distance from the anchor (X_0=0). Absolute difference modulo 2 is Rule 90 in the tilted chart. Folding the original gap X_(j+1)−X_j 39 times gives (1+shift)^40 on sites modulo 2. Since 40=32+8, the read is just X_0+X_8+X_32+X_40. In particular, a DP tracks the number of survivors already kept and a one-bit parity accumulator; only survivor ranks 8, 32, and 40 toggle it. After survivor 40, any unused deletion budget is placed by an ordinary binomial coefficient, not simulated. This generalizes to arbitrary depth by taking the submasks of the binary digits of depth+1.

Use 47 positive candidate sites so there are at least 40 survivors. Their maximum ordinary span is 208, below the minimum prime-hit separation 214. Each of the 48 wheel phases therefore satisfies the [exact occupancy transform](https://github.com/eliottcassidy2000/math/blob/f724cf32cfd7f24490cb3cc19b853ada943f7a63/research/gilbreath-large-prime-deletion-density-all-order-occupancy-transform.md). The DP returns, at seven distinct deletions, **1,464,506,104 even** and **1,554,285,848 odd** masks. With 46 slots and six deletions it independently recovers **230,711,848 even** and **218,895,464 odd**, including every value in the [nonbinary census](https://github.com/eliottcassidy2000/math/blob/2c6e1b075db184c86833cc259569ef48027d0c8b/research/hardy-gilbreath-seven-wheel-fold39-six-prime-exact-density.md).

## Seventh-order nonbinary coefficient, minus the missing census

From the sixth-order census, padding by slot 47 changes the bad counts to N_4=4, N_5=254, N_6=4684. Padding is exact: a size-k deletion mask that includes the new last slot has at most k−1 deletions within the old window and therefore cannot need the new slot as a survivor. With N_7 the still-unknown seven-site bad-mask count in 47 slots, the seventh coefficient is **105 N_7 − 1,609,790**. By full-gap value 4,6,8,10,12, the additive constants are respectively −3,326,680; 2,765,140; −923,580; −50,750; −73,920. A new value has constant zero. Thus a seven-site run need keep only values ≥4 in full units; exact counts for 0 and 2 follow by subtraction from the parity totals.

## Replay

~~~js

const gcd=(a,b)=>b?gcd(b,a%b):a;
const W=Array.from({length:209},(_,i)=>i+1).filter(i=>gcd(i,210)===1);
function comb(n,k){if(k<0||k>n)return 0n;k=Math.min(k,n-k);let z=1n;for(let j=1;j<=k;j++)z=z*BigInt(n-j+1)/BigInt(j);return z;}
function census(L){
 const max=L-40,C=Array.from({length:max+1},()=>[0n,0n]),phase=[];
 for(let s=0;s<48;s++){
 const X=j=>(W[(s+j)%48]+210*Math.floor((s+j)/48)-W[s])/2;
 const Ct=C.map(()=>[0n,0n]);let S=Array.from({length:40},()=>[0n,0n]);S[0][0]=1n;
 for(let j=1;j<=L;j++){
  const T=Array.from({length:40},()=>[0n,0n]);
  for(let r=0;r<40;r++)for(let b=0;b<2;b++)if(S[r][b]){
   if(j-r<=max)T[r][b]+=S[r][b];
   let bt=b^((r===7||r===31||r===39)?X(j)&1:0);
   if(r===39){for(let k=j-40;k<=max;k++)Ct[k][bt]+=S[r][b]*comb(L-j,k-(j-40));}
   else T[r+1][bt]+=S[r][b];
  }
  S=T;
 }
 for(let k=0;k<=max;k++)for(let b=0;b<2;b++)C[k][b]+=Ct[k][b];
 phase.push(Ct.at(-1).map(String));
 }
 C.forEach((v,k)=>{if(v[0]+v[1]!==48n*comb(L,k))throw Error("census");});
 return [C,phase];
}
function transform(L,A){
 const max=A.length-1,Q=Array.from({length:max+1},()=>Array(max+1).fill(0n));Q[0][0]=1n;
 for(let j=1;j<=max;j++)for(let k=1;k<=j;k++)Q[j][k]=Q[j-1][k-1]+BigInt(k)*Q[j-1][k];
 let F=1n;return A.map((_,j)=>{let z=0n;F=1n;for(let k=0;k<=j;k++){
   if(k)F*=BigInt(k);for(let l=k;l<=j;l++)z+=A[k]*F*Q[l][k]*comb(j,l)*(-BigInt(L))**BigInt(j-l);
  }return z;});
}
const C=census(47),R=census(46);
const assert=(x)=>{if(!x)throw Error("parity census");};
assert(String(C[0].at(-1))==="1464506104,1554285848");
assert(String(R[0].at(-1))==="230711848,218895464");
const span=Math.max(...W.map((v,s)=>W[(s+47)%48]+210*Math.floor((s+47)/48)-v));
assert(span===208);
console.log([C[0].map(r=>r.map(String)),C[1],transform(47,C[0].map(r=>r[1])).map(String),R[0].at(-1).map(String),
transform(47,[0n,0n,0n,0n,4n,254n,4684n,0n]).map(String)]);

~~~
