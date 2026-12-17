# Gilbreath: every positive subceiling append renews the band through two million

**Finite actual-prime result.** On every one of the 148,932 actual prime prefixes ending at odd q<=2,000,000, *every positive integer first half-gap up to the old exact ceiling* gives a new edge whose *entire positive band up to its new ceiling* is safe. The hypothetical appends range over all such integers, not only consecutive-prime increments or one-prime deletions. Both leading values are 1 if the second append is taken within the new ceiling. This certifies one renewal, not indefinite renewal or a uniform bound on actual next prime gaps.

## Exact two-append criterion for positive gaps

Write a_0,...,a_(L−1) for chronological old drivers, U=1+sum a, and suppose every first x in [1,U] is safe, where safe means the new leading value is 1. Let b_0=x, b_(i+1)=|b_i−a_i| be its new right edge in half-units. By the [positive gap criterion](https://github.com/eliottcassidy2000/math/blob/8b5faf4858562d20ad35703db96c6c1e394f89f1/research/gilbreath-positive-gap-band-single-prime-deletion.md), the new band fails to be full exactly when some b_i exceeds 1+sum_(j>i)b_j by more than the allowance delta_(i,0). There is an extra unit of slack only at i=0 because x>0.

Let F_k(z) be the sum of every value of the orbit starting at z just before driver a_k, including the initial and terminal values. Thus F_L(z)=z and F_k(z)=z+F_(k+1)(|z−a_k|). The exact criterion for renewal for every allowed first x is
```
a_i <= 1 + delta_(i,0) + min_(z>=0) F_(i+2)(z)     (0<=i<=L−2).
```
The last old driver already satisfies a_(L−1)<=1+delta_(L−1,0) by positivity of the old band, and b_L is binary by local passing. For sufficiency use b_i−b_(i+1)<=a_i and bound the remaining sum by the minimum. For necessity, any minimum is attained at some z<=sum_(j>=i+2)a_j, because above that sum all subtractions are positive and F is strictly increasing. Choose x=z+sum_(j<=i+1)a_j. This x is within the old ceiling and is positive whenever the inequality fails, since the failure requires a_i>=2. Its first i+2 subtractions realize the bound with equality, so it opens a positive hole. The exact height-capped dynamic program from the [zero-anchored test](https://github.com/eliottcassidy2000/math/blob/26ab7e52dbdbbfc57c71e5d7be5cf5c3f4f81e5d/research/gilbreath-leading-two-append-exact-height-capped-dynamic-test.md) applies with the displayed one-unit adjustment.

This is not a tautology from the old positive band. For the synthetic a=(4,2,1), the old band is [1,8]. Choosing x=6 leaves the leading value 1 and yields b=(6,2,0,1), but its next half-gap 1 fails. On the actual prefix at q=29, x=4 (the skip to 37) is instead a witness only against the older test that includes zero.

## Wider deduction from published numerical inputs

Assume the separately reported Sponaugle row-1199 binary cutoff and published maximum-prime-gap census, in the exact finite range described in the [underlying deduction](https://github.com/eliottcassidy2000/math/blob/173833f7fcd2100e64e56f601799e314d457da26/research/gilbreath-complete-entrance-interval-through-sponaugle-anchor.md). Their joint consequence for each old true-prime edge there is a_i<=738 at every depth, and a_i<=1 for i>=1199. The [permanent prime-prefix certificate](https://github.com/eliottcassidy2000/math/blob/10531a770e9b2fc5fafb480c350ea743ef6c7016/research/littlewood-gilbreath-rooted-ceiling-32253-aligned-anchor.md) starts at q=1,742,539, below the independently tested two-million overlap. It gives at least 3,902 odd drivers at depths >=57,344 on **every positive-integer completion** of that fixed prefix.

For any hypothetical first half-gap x in [1,U], the extended edge b is one of those completions. For every old index i<1199, its new remaining sum below index i+1 is therefore at least 3,902, whereas b_i−b_(i+1)<=a_i<=738. For i>=1199 the same difference is at most 1 even without a parity bound. Also b_L<=1 because the first x passes. This proves the entire new band is safe, even including zero, for arbitrary hypothetical first appends within the old ceiling on this late range. In particular the positive two-append result holds from the start through the reported cutoff, about **2.4×10^17** in the starting prime. The hypothetical appended endpoints are not constrained to that range: only the **old true edge** uses the reported cutoff; the new edge uses the permanent prefix guarantee. This is a deduction from numerical inputs, not a rerun of the Sponaugle computation, and it certifies two appends only.

## Fast simultaneous certificate on the actual prime array

A driver of odd value forces at least one odd state in the two adjacent orbit positions, regardless of the integer starting state. From any 2H odd drivers one can choose H of a single index parity, so the chosen pairs are disjoint and their contributions to F are at least H. Take H to be the maximum old driver, and read these odd positions beginning two levels below the last nonbinary driver. This proves every exact renewal inequality at once. A shorter prefix of the parity strip is used if it already supplies the 2H positions; the remaining strip does not have to be inspected. This is the common parity subcertificate of the [matching veto](https://github.com/eliottcassidy2000/math/blob/f41751c5550fa504ac8882206b58c914b3089701/research/gauss-gilbreath-two-append-matching-veto.md), not a replacement of the exact fallback.

The [packed actual right-edge verification](https://github.com/eliottcassidy2000/math/blob/8df4f1727dea76d02e7046e730b81e13d415da81/research/gilbreath-packed-right-edge-midpoint-two-million.md) supplies the independently replayed finite cutoff: no nonbinary driver was past depth 112 in this sieve. The [one-step ceiling census](https://github.com/eliottcassidy2000/math/blob/eedfb1f5a9f3944d1b895cb2cea24b24f0346d8a/research/gilbreath-leading-one-exact-gap-hole-criterion.md) verifies the old band for every endpoint in the same range. Given those finite receipts, the replay needs only the first 512 edge cells. It uses 148,843 odd-pair certificates, nine exact small fallbacks, and 80 already-binary edges. The odd-pair test never reads past the first **375** cells. The independent literal audit tests all 16,985 positive appends on the first 239 endpoints.

```js
function run(N=2000000,M=512){
const c=new Uint8Array(N+1),P=[];
for(let x=2;x<=N;x++)if(!c[x]){P.push(x);for(let y=x*x;y<=N;y+=x)c[y]=1;}
let a=new Int32Array(M),L=0,binary=0,exact=0,matching=0,uncert=[],badPositive=[],badZero=[],maxRead=0,audited=0;
for(let n=1;n<P.length;n++){
 let hi=-1,H=1;
 for(let i=0;i<Math.min(L,112+1);i++)if(a[i]>1){hi=i;H=Math.max(H,a[i]);}
 if(hi===-1)binary++;
 else {
  let j=hi+2,ones=0;
  for(;j<Math.min(L,M)&&ones<2*H;j++)ones+=a[j]&1;
  if(ones>=2*H){matching++;maxRead=Math.max(maxRead,j);}
  else if(L>M)uncert.push([P[n],hi,H,ones]);
  else {
   exact++;
   let F=Uint32Array.from({length:H+1},(_,x)=>x),m1=0,m2=0,w1=0,w2=0,remain=0;
   const total=a.slice(0,L).reduce((s,v)=>s+v,0);
   for(let i=L-1;i>=0;i--){
    const z=a[i];
    if(i+1<L&&z>1+m2){const x=total-remain+a[i+1]+w2;const w=[P[n],i,z,m2,x];badZero.push(w);if(z>1+(i===0)+m2)badPositive.push(w);}
    const G=new Uint32Array(H+1);let m=H,w=0;
    for(let x=0;x<=H;x++){const y=Math.abs(x-z);G[x]=Math.min(H,x+(y<=H?F[y]:H));if(G[x]<m){m=G[x];w=x;}}
    F=G;[m2,m1]=[m1,m];[w2,w1]=[w1,w];remain+=z;
   }
  }
 }
 if(n<240){const caps=(b)=>{let S=1,z=true,p=true;for(let i=b.length-1;i>=0;i--){if(b[i]>S)z=false;if(b[i]>S+(i===0))p=false;S+=b[i];}return [z,p,S];};
  const v=a.slice(0,L);const [z0,p0,T]=caps(v);if(!z0||!p0)throw Error("starting edge "+P[n]);
  let zz=true,pp=true;for(let x=1;x<=T;x++){let u=x,B=[x];for(const z of v){u=Math.abs(u-z);B.push(u);}const [z,p]=caps(B);if(!p)pp=false;if(!z)zz=false;audited++;}
  if((!zz)!==badZero.some(w=>w[0]===P[n])||(!pp)!==badPositive.some(w=>w[0]===P[n]))throw Error("audit "+P[n]);
 }
 if(n+1===P.length)break;
 let x=(P[n+1]-P[n])/2;
 for(let j=0;j<Math.min(M,L);j++){const z=a[j];a[j]=x;x=Math.abs(x-z);}
 if(L<M)a[L]=x; L++;
}
return {count:P.length-1,last:P.at(-1),matching,exact,binary,uncert,maxRead,badPositive,badZero,audited};}
const r=run();
if(r.count!==148932||r.last!==1999993||r.matching!==148843||
   r.exact!==9||r.binary!==80||r.uncert.length||r.maxRead!==375||
   r.badPositive.length||JSON.stringify(r.badZero)!==JSON.stringify([[29,0,3,1,4]])||
   r.audited!==16985)throw Error(JSON.stringify(r));
console.log(r);
```
