# Consecutive chord-gap moments: a macroscopic carry has a half-sized neighbor

**PROVED for the balanced palindrome score.** Let L_m and R_m be the preceding and following positive score gaps at a uniformly chosen interior address, each divided by 4^m. For u,v>0 put q=u+v>1, x=2^q, ρ=1−1/x and T=x²/(4(x−1)). Let Z_b be the binary fraction with independent digits equal to 1 with probability b. Then
```
E[L_m^u R_m^v] ~ 2 sqrt(pi m) T^m (
    2^(−v) x^(−1) E[Z_(1/x)^q]
  + 2^(−u) ρ E[Z_ρ^q]
).
```
The neighboring gaps are not independent. In particular E[L_m R_m] ~ (1/2) sqrt(pi m) (4/3)^m, and the ordinary Pearson correlation of the two gaps tends to **1/2**. This uses the same leading scale as [Cauchy's one-gap second moment](https://github.com/eliottcassidy2000/math/blob/bf5a25aae6c1d7d855510e7afea97f4a33d4706c/research/cauchy-chord-palindrome-supercritical-moment-exact-prefactor.md), but reads the same extreme in its ordered neighborhood, not from a histogram.

## Carry identities for the two kinds of middle vertex

Use the [positive adjacent drop](https://github.com/eliottcassidy2000/math/blob/0957ebf16a6f92d330282a0883c37604a2a08eaa/research/chord-palindrome-pruning-binomial-rank-screen.md) with pivot type (a,b): the pair is P 0 1^a 0^b followed by P 1 0^(b+1) 1^(a−1).

* If the middle vertex ends in b≥1 zeros, use it as the lower endpoint of its forward pivot (a,b). Write it P' 1 0^b by folding the prefix P 0 1^(a−1) into P'. Thus its backward pivot is (1,b−1). When b is long and a fixed, the two stripped-prefix fractions agree in the limit (their prefixes differ only by a fixed suffix), and the backward scale is exactly half the forward scale.
* If the middle vertex ends in ones, use it as the upper endpoint of the preceding pivot (a,b), so a≥2. Its forward pivot has type (a−1,0), with prefix P 1 0^b. When a is long and b fixed, again both prefix fractions agree, and the forward scale is half the backward scale.

The extreme global endpoints are excluded. Each can change a sum by at most O(2^(qm)) before division by the number of addresses, because every normalized gap is O(2^m). This is o(T^m sqrt(m)), since x/4<T.

## Moment calculation

Apply the binomial reweighting from the single-gap prefactor at power q. On the long-zeros side with a fixed, the tilted remaining prefix has asymptotic ones fraction ρ and length proportional to m. For middle vertices ending in zeros, after dividing both gaps by 2^b the pair tends to (Z_ρ/2,Z_ρ). The contribution is therefore 2^(−u) times the long-zero prefactor. The other side, where a−1 exceeds b and b is fixed, gives zero after scaling both gaps by 2^(a−1): the preceding pivot scale is only 2^(b−1). For middle vertices ending in ones, on the long-ones side with b fixed the normalized pair analogously tends to (Z_(1/x),Z_(1/x)/2). Its contribution is 2^(−v) times the long-one prefactor. The long-zero side with a fixed gives zero there. In each calculation the two scaled gaps are uniformly bounded: the adjacent partner's carry scale is at most the larger carry scale of the chosen pivot, and the single-gap bounds apply to both. The short-run weights are the same summable geometric weights as in the prefactor proof. These are precisely the conditions needed to take limits under the fixed-short-run reweighting and then sum. Using N−2 rather than N−1 for normalization does not change the prefactor.

At u=v=1 the mixed prefactor is half the single-gap second moment. The endpoint exclusions have exponentially negligible effect on either second moment by the same large-gap bound. The first moments are O(sqrt(m)), from the total score range or the [critical-window result](https://github.com/eliottcassidy2000/math/blob/3f23dacd0b469d8b6484e1f036a0adb2ce7e8b13/research/riemann-chord-gap-critical-moment-window.md). Thus the product of the means and the square of either mean are negligible in the covariance and variances. The correlation follows.

## Exact finite sums

The [rank-distance split](https://github.com/eliottcassidy2000/math/blob/ec424e71f6ec57aef2ee9d86d54ef677788e1456/research/heraclitus-chord-rank-distance-quantiles-budgeted-pruning.md) with windows of two or three words gives both sums without listing the addresses. For each longest-common-prefix type and parity, both drops are affine in the same free prefix integer y. Its first two raw moments over fixed-weight binary strings come from appending a bit (y→2y+bit). Multiplying two affine marks retains their cross term; two separate radial band summaries would not. This is the ordered analogue of the archive's [radial band filter](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/radial-band-filter/README.md), not an analytic transfer to a global L-function or a Chan–Pak coverage result.

The ratios sum L·R / sum G² at m=3,5,8,20,40,80 begin 0.411129568, 0.483586396, 0.497342608, 0.499962002, 0.499999911, 0.499999999 (rounded down at nine decimals). The first three sizes are checked by direct enumeration.

```js
const B=Array.from({length:201},(_,n)=>Array(n+1).fill(0n));
for(let n=0;n<B.length;n++)for(let k=0;k<=n;k++)B[n][k]=k===0||k===n?1n:B[n-1][k-1]+B[n-1][k];
const choose=(n,k)=>k<0||k>n?0n:B[n][k];
function unrank(n,k,j){let s="";for(;n>0;n--){const a=choose(n-1,k);if(j<a)s+="0";else{s+="1";j-=a;k--}}return s;}
function rank(n,k,U){
 if(U<0n)return 0n;
 if(U>=(1n<<BigInt(n))-1n)return choose(n,k);
 let ans=0n;
 for(let i=n-1;i>=0;i--)if((U>>BigInt(i))&1n){ans+=choose(i,k);k--;}
 return ans+BigInt(k===0);
}
function H(s){let a=0n,h=0n,p=0n;for(const x of s+[...s].reverse().join("")){const b=BigInt(x);if(!b)h+=a+p;a=2n*a+b;p=b;}return h;}
function triples(m){
 const N=choose(2*m-1,m-1),edge=H("1"+unrank(2*m-1,m-1,0n))-H("1"+unrank(2*m-1,m-1,N-1n));
 let xx=0n,xy=0n;const seen=new Map(),hh=x=>{if(!seen.has(x))seen.set(x,H(x));return seen.get(x);};
 function M(n,w){if(w<0||w>n)return [0n,0n,0n];if(n===0)return [1n,0n,0n];const k=n+":"+w;if(M.C.has(k))return M.C.get(k);
  const [a,b,c]=M(n-1,w),[d,e,f]=M(n-1,w-1);
  const out=[a+d,2n*(b+e)+d,4n*(c+e+f)+d];M.C.set(k,out);return out;
 }
 M.C=new Map();
 for(let s=2;s<=3;s++)for(let p=1;p<2*m;p++)for(let w=1;w<=Math.min(p,m);w++){
  const h=2*m-p-1,k=m-w,A=choose(h,k),B=choose(h,k-1);
  for(let a=1;a<s;a++){
   if(BigInt(a)>A||BigInt(s-a)>B)continue;
   const U=Array.from({length:s},(_,i)=>i<a?"0"+unrank(h,k,A-BigInt(a-i)):"1"+unrank(h,k-1,BigInt(i-a)));
   if(p===1){const X=U.map(u=>hh("1"+u)),a=X[0]-X[1];if(s===2)xx+=a*a;else xy+=a*(X[1]-X[2]);continue;}
   const Z=["100","101","110"].map(t=>U.map(u=>hh(t+u)));
   for(let d=0;d<2;d++){
    const [n,y,y2]=M(p-2,w-1-d);
    if(!n)continue;
    const slope=i=>Z[2][i]-Z[2][i+1]-Z[0][i]+Z[0][i+1];
    const off=i=>Z[d][i]-Z[d][i+1],j=s-2;
    const T=slope(0)*slope(j)*y2+(slope(0)*off(j)+slope(j)*off(0))*y+off(0)*off(j)*n;
    if(s===2)xx+=T;else xy+=T;
   }
  }
 }
 return [N,edge,xx,xy];
}
for(const m of [3,5,8,20,40,80]){const [N,sum,x,y]=triples(m);
 if(m<=8){let X=Array.from({length:Number(N)},(_,i)=>H("1"+unrank(2*m-1,m-1,BigInt(i)))),g=X.slice(1).map((z,i)=>X[i]-z);
 if(g.reduce((s,x)=>s+x*x,0n)!==x||g.slice(1).reduce((s,x,i)=>s+x*g[i],0n)!==y)throw Error("check");}
 console.log([m,Number(y*1000000000n/x)/1e9]);}
```
