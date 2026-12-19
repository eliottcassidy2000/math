# Every fixed-lag chord-gap correlation has a dyadic limit

**PROVED for the balanced palindrome score.** For each fixed positive integer lag h, the Pearson correlation between gaps h ranks apart tends to **2^(-h)**. This extends the [lag-one calculation](https://github.com/eliottcassidy2000/math/blob/826ef7a872790c1675990e389fdfe8a84c1f8488/research/erdos-chord-palindrome-adjacent-gap-mixed-moments-half-shadow.md). The [marked geometric shadow](https://github.com/eliottcassidy2000/math/blob/3e967674246b68c9ec2c6745ff0b1fc8544187fd/research/chord-palindrome-macroscopic-geometric-carry-shadow.md) controls one side; the new point is control of the opposite side after assigning each pair to its larger gap. This is a local distribution statement, not a pruning or a Chan–Pak coverage result.

## Charge each pair to its larger gap

Let g_i be the normalized positive drop of the i-th consecutive balanced pair. For g_i, sum g_j/g_i over j=i±h such that g_j<g_i, with ties half-charged and missing neighbors contributing zero. Call the sum B_i, so 0≤B_i≤2. Counting each unordered pair once gives
```
sum_i g_i g_(i+h) / sum_i g_i² = E_weighted[B_i],
P_weighted(i)=g_i²/sum_j g_j².
```
Under this weighting the [supercritical saddle](https://github.com/eliottcassidy2000/math/blob/bf5a25aae6c1d7d855510e7afea97f4a33d4706c/research/cauchy-chord-palindrome-supercritical-moment-exact-prefactor.md) makes one carry run grow linearly with m, the other tight, and both prefix letter counts linear in m. A bounded number of prescribed initial and final prefix digits before gap-squared reweighting converge to independent draws from the corresponding biased Bernoulli law. This is sampling without replacement from the two counts; under gap-squared reweighting, the leading fraction gets its square tilt and finite trailing digits keep the same limit. To justify this last assertion, approximate the leading fraction by its first J digits, use the finite-coordinate convergence at both ends, then let J grow; the fraction error is at most 2^(-J). In particular encountered trailing runs of fixed letters stay tight, and the normalized leading fraction stays away from zero in probability in the sense that the probability it is below ε tends to zero as ε→0.

The marked shadow contributes 2^(-h)+o(1) in probability. To control the other side, use the [exact affine coefficients](https://github.com/eliottcassidy2000/math/blob/0957ebf16a6f92d330282a0883c37604a2a08eaa/research/chord-palindrome-pruning-binomial-rank-screen.md) for a pivot P 0 1^a 0^b → P 1 0^(b+1) 1^(a−1).

- **Long zeros, looking right.** If a=1, write P=Q 0 1^t. The next pivot is of type (t+1,b+1) with prefix Q. It is still a long-zero pivot. Its gap is (2+o(1)) times the old gap: the leading slope changes from 8·4^b to 2^(t+3)·4^(b+1), and the stripped integer prefix shrinks by a factor asymptotic to 2^(t+1). This can continue only when the new short parameter still equals one. If instead a≥2, the upper word ends in many zeros followed by r=a−1≥1 ones. Its last r+h bits form the lexicographically first length-(r+h), weight-r suffix. There are binom(r+h,r)≥h+1 such suffixes, so the next h gaps never need to change the preceding prefix. Their pivot suffix lengths are bounded by r+h. Thus their normalized gaps are bounded for bounded r and h, whereas the original gap tends to infinity in probability.
- **Long ones, looking left.** If b=0 and P=Q 1 0^t, the preceding pivot has type (a+1,t) and prefix Q. The leading long-one slope changes from 8·4^(a−1) to 2^(t+3)·4^a, while the same prefix factor 2^(t+1) is lost. The gap again grows by a factor tending to two. If b≥1, the lower word ends in many ones followed by b zeros. Its last b+h bits are the lexicographically largest suffix with b zeros. The previous h gaps stay inside the block of binom(b+h,b)≥h+1 suffixes, so are bounded on the normalized scale when b is bounded.

Iterate at most h times. By the tight prefix-run remark, a finite cutoff on all encountered short parameters loses arbitrarily little weight. On this event the opposite h-neighbor is either (2^h+o(1)) times the original, and is charged to that larger gap rather than here, or its ratio tends to zero after entering the bounded suffix regime. Missing neighbors cause no charge. Thus B_i→2^(-h) in probability, and boundedness proves the ratio limit.

To pass to Pearson correlation, removing up to h endpoint terms from either square sum has negligible effect. The inherited bound max g_i=O(2^m), the count N~4^m/(2√(πm)), and E[g²]~√(πm)(4/3)^m give this directly for fixed h. Squared mean and product of means are O(m), negligible by the same second-moment asymptotic. This proves the correlation limit.

## Exact fixed-lag replay

Use the consecutive-window affine moment method from the lag-one proof, with windows of h+2 points. At m=80, the mixed/second ratios for lags 2,3,4,5 are 0.250000000318, 0.125000000355, 0.062500000330, 0.031250000344 (truncated). These are arithmetic checks, not the limit proof, and no uniform-in-h error is claimed.
```js

const B=Array.from({length:181},(_,n)=>Array(n+1).fill(0n));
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
function product(m,lag){
 const N=choose(2*m-1,m-1),edge=H("1"+unrank(2*m-1,m-1,0n))-H("1"+unrank(2*m-1,m-1,N-1n));
 let xx=0n,xy=0n;const seen=new Map(),hh=x=>{if(!seen.has(x))seen.set(x,H(x));return seen.get(x);};
 function M(n,w){if(w<0||w>n)return [0n,0n,0n];if(n===0)return [1n,0n,0n];const k=n+":"+w;if(M.C.has(k))return M.C.get(k);
  const [a,b,c]=M(n-1,w),[d,e,f]=M(n-1,w-1);
  const out=[a+d,2n*(b+e)+d,4n*(c+e+f)+d];M.C.set(k,out);return out;
 }
 M.C=new Map();
 for(const s of [2,lag+2])for(let p=1;p<2*m;p++)for(let w=1;w<=Math.min(p,m);w++){
  const h=2*m-p-1,k=m-w,A=choose(h,k),B=choose(h,k-1);
  for(let a=1;a<s;a++){
   if(BigInt(a)>A||BigInt(s-a)>B)continue;
   const U=Array.from({length:s},(_,i)=>i<a?"0"+unrank(h,k,A-BigInt(a-i)):"1"+unrank(h,k-1,BigInt(i-a)));
   if(p===1){const X=U.map(u=>hh("1"+u)),a=X[0]-X[1],j=s-2;if(s===2)xx+=a*a;else xy+=a*(X[j]-X[j+1]);continue;}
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

for(const m of [5,10,20,40]) console.log(m,[2,3,4,5].map(h=>{
 const [N,S,x,y]=product(m,h); return Number(10n**12n*y/x)/1e12;
}));
```
