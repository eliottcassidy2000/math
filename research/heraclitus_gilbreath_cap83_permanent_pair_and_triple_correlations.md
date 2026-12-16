# The cap-83 row retains 52 pair correlations and 1,586 triple interactions

This extends the [39-site weighted cap-83 leading row](https://github.com/eliottcassidy2000/math/blob/fb19bc929a48669b641ede4a73b6d555da2060a8/research/gilbreath-shift-thirty-weighted-cap83-and-exact-tail-thinning.md) and [Fermat's isolated two-site collision](https://github.com/eliottcassidy2000/math/blob/0afdb0780700dd8aee7721fee1bdcdb18c1a56d2/research/fermat-gilbreath-thinning-poisson-binomial-and-permanent-collision.md). Keep the whole exception bank in the original 39-site row, not just one favored collision. All finite CRT choices below are uniform conditional on avoiding endpoint residue classes. The active primes are processed first; thereafter the clean primes may be processed without addresses if one wants the count, but that count does not reconstruct named interactions.

## Local collision fingerprints

For a fixed subset S of marked sites let `s(S)=Pr(all sites of S survive)`. At a prime with a legal classes, its local factor is `1-b(S)/a`, where b is the number of distinct legal classes represented by S. This follows by counting forbidden choices. Across primes the factors multiply. Hence the moment ratio `rho(S)=s(S)/prod_{i in S}s({i})` can be computed without enumerating any full masks.

For a pair, a protected member gives local rho=1, a legal collision gives a/(a−1), and two distinct legal classes give `f=(a(a−2))/(a−1)^2`. The sign of covariance is the sign of rho−1. At any collision-free continuation all pair ratios are multiplied by the same f, so they retain their ordering and can cross one only downward.

For a triple define the pair-adjusted ratio
`Theta=s(ijk)s(i)s(j)s(k)/(s(ij)s(ik)s(jk))`.
This is a multiplicative interaction diagnostic, not the third cumulant. If any member is protected, the local ratio is 1. If all are legal and distinct, it is
`g=(a−3)(a−1)^3/[a(a−2)^3]=1−(2a−3)/[a(a−2)^3]`.
A single collided pair gives `1/f`; a three-way collision gives `(a−1)/a`. All follow by counting b(S) for the seven subsets. The 39-site bank has no legal triple deletion. Each subsequent clean prime multiplies every triple ratio by the same g. Thus the exception partitions determine the ranked named signals; the clean tail has only one scalar per order.

## Permanent census

At cap 2011 the complete wheel has strictly positive covariance for exactly 52 of the 741 pairs, the ones with a legal collision, and negative covariance for the remaining pairs. All 52 stay positive after *every finite choice of later primes*. Indeed q>2011 has a=q−11. The total remaining damping for pairs is bounded below using every integer k≥2000 in the telescoping product `prod(1−1/k^2)=1999/2000`. All comparisons are exact. There is a stronger statement despite unequal marginal probabilities: exactly the same 52 two-site count laws have no real-rooted probability polynomial and clear both sites more often than their same-mean binomial, even after any later finite bank. Writing their marginal survivals as u,v and joint survival as w, the discriminant is (u+v)^2−4w and the clearance excess is w−((u+v)/2)^2. A clean prime scales 4w/(u+v)^2 by f again.

There are 9,139 triples. At cap 2011 exactly 1,587 have Theta>1 and 7,552 have Theta<1. Of the positive ones, 1,572 are certified immediately against every later prime, and 14 more are certified with a finite pass through 100,000. The remaining triple, half-offsets **(69,104,303)**, crosses down at **2683** if all clean primes are used in increasing order. Thus 1,586 triple ratios provably remain above one after any later finite extension of the cap-2011 wheel. Every negative ratio stays below one. The remaining one is genuinely sensitive to the chosen subset of later primes.

For cap M≥2011, all unseen q have a=q−11 and `1-g<2/(a−2)^3`. The product of any finite subset is at least `1−sum_{k>=M−12}2/k^3 >= 1−1/(M−13)^2` by integration from M−13. The replay bounds the intermediate product outward with fixed-point integer arithmetic. A clean tail may drive all absolute survival probabilities small; permanent sign is a statement about each finite wheel, not a claim of a positive limiting covariance.

## Replay

```js
const E=[0,30,62,99,137,167,215,245,275,305,335], T=69797929287393764063439298823113n;
const M=100000, comp=new Uint8Array(M+1), primes=[];
for(let q=2;q<=M;q++)if(!comp[q]){
 if(q>2)primes.push(q);
 if(q*q<=M)for(let j=q*q;j<=M;j+=q)comp[j]=1;
}
const R=Array.from({length:334},(_,i)=>i+1).filter(x=>!E.includes(x)&&primes.filter(q=>q<=83).every(q=>(T+2n*BigInt(x))%BigInt(q)!==0n));
let active=[],F=[1n,1n],G=[1n,1n];
const mul=(v,x,y)=>{v[0]*=x;v[1]*=y;};
const f=a=>[a*(a-2n),(a-1n)**2n],g=a=>[(a-3n)*(a-1n)**3n,a*(a-2n)**3n];
for(const q of primes.filter(q=>q>83&&q<=2011)){
 const e=new Set(E.map(x=>x%q)), b=R.map(x=>e.has(x%q)), s=R.map(x=>x%q), events=s.filter((x,i)=>!b[i]&&s.indexOf(x)!==i);
 const a=BigInt(q-e.size);
 if(b.some(Boolean)||events.length)active.push({a,b,s});
 else {mul(F,...f(a));mul(G,...g(a));}
}
const must=(b)=>{if(!b)throw Error('certificate');};
must(R.length===39&&active.length===29);
let pairs=0, triples=0, permanent=0, suspect=[];
for(let i=0;i<R.length;i++)for(let j=0;j<i;j++){
 let P=F.slice(),hits=0;
 for(const {a,b,s} of active)if(!b[i]&&!b[j]){
  if(s[i]===s[j]){mul(P,a,a-1n);hits++;}
  else mul(P,...f(a));
 }
 const [x,y]=P;
 if(hits){
  must(x*1999n>y*2000n);pairs++;
  let u=1n,v=1n,w=1n,d=1n;for(const {a,b,s} of active){
   const x=BigInt(!b[i]),y=BigInt(!b[j]),c=BigInt(x>0n&&y>0n&&s[i]===s[j]);
   u*=a-x;v*=a-y;w*=a-x-y+c;d*=a;
  }
  must(4n*w*d*F[0]*1999n>(u+v)**2n*F[1]*2000n);
 }
 else must(x<y);
 for(let k=0;k<j;k++){
  let V=G.slice();
  for(const {a,b,s} of active)if(!b[i]&&!b[j]&&!b[k]){
   const n=new Set([s[i],s[j],s[k]]).size;
   must(n!==1);
   if(n===2){const [u,v]=f(a);mul(V,v,u);}
   else mul(V,...g(a));
  }
  const [x,y]=V;
  must(x!==y);
  if(x>y){
   triples++;
   const D=BigInt(2011-13)**2n;
   if(x*(D-1n)>y*D)permanent++;
   else suspect.push({x,y,t:[R[k],R[j],R[i]]});
  }
 }
}
must(pairs===52&&triples===1587&&permanent===1572&&suspect.length===15);
const H=10n**40n; let L=H,U=H, crossings=[];
for(const q of primes.filter(q=>q>2011)){
 const [n,d]=g(BigInt(q-11));
 L=L*n/d;U=(U*n+d-1n)/d;
 suspect=suspect.filter(({x,y,t})=>{
  if(x*U<y*H){crossings.push([t,q]);return false;}
  must(x*L>y*H);return true;
 });
}
must(JSON.stringify(crossings)==='[[[69,104,303],2683]]');
const D=BigInt(M-13)**2n;
for(const {x,y} of suspect){must(x*L*(D-1n)>y*H*D);permanent++;}
must(permanent===1586);
console.log({pairs,triples,crossings,permanent});
```

This is a finite CRT interaction calculation plus certified monotone extension. It does not prove primality of any endpoint, Gilbreath, or independence of addresses.
