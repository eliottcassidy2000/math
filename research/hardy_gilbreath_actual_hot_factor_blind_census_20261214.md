# Census of actual fold-selected hot composites through 200,000

This complements the isolated [Erdős–Shannon 88,303 fixture](https://github.com/eliottcassidy2000/math/blob/50bfa267cf8a5ae603ec31ea0fe3c19c0fc98299/research/gilbreath_polynomial_prime_rank_factor_bank_obstruction_20261214.md) and the [larger individual Nemenyi examples](https://github.com/eliottcassidy2000/math/blob/9eabccac793a9d42a731d6c60d2b7e90f1400d21/research/nemenyi_gilbreath_factor_bank_prime_rank_obstruction_20261214.md). The contribution is a complete finite denominator, not a larger individual record.

Among prime launches P≤200,000 with half-gap D>1, full reserve R≥2 and successor fold F(D)≤R−1, there are **11,806 eligible launches**. The full prior prime tape produces **12,094** pairs (launch, earlier hot address), where 1≤a<D and F(a)>R−1. Of those pairs **1,177** have no shared-factor witness in the complete symmetric ten-rank window, even reading every odd label in that interval and padding on the right by the entire trial range 2(D−1). Counts of pairs are not counts of distinct launches, and the reserve R−1 is counterfactual; none is a failure of the full prime calculation.

The maximum clearance for this exact padded window in the census is 71 ranks, at P=197837 → 197887. The selected label 197881=433·457 has F(22)=3 while F(25)=0 at cap 2. Its ten-entry old prefix is [3,9,1,1,0,7,0,0,1,3]. At radius 71 the physical interval is [197023,198673+48]; at radius 72 the left boundary is 197009, so the interval first contains the same-factor label 197015. A second case shows that clearance is not restricted to R=2: at P=171103 → 171131 the label 171107=397·431 has F(2)=4 while F(14)=2 at cap 3, with 62-rank clearance.

**Exact test.** For an odd composite n with least factor q, the nearest distinct odd labels sharing a prime factor with n are n±2q when positive. In a contiguous odd interval containing n, nontrivial gcd is therefore absent exactly when both boundaries are strictly inside [n−2q,n+2q]. This converts the hit radius to a binary search on the prime list, preserving the right padding explicitly. No primality independence or random gap assumption enters.

```js
function scan(N){
const M=N+4000, sp=new Uint32Array(M+1),p=[];
for(let i=2;i<=M;i++){if(!sp[i]){sp[i]=i;p.push(i);if(i*i<=M)for(let j=i*i;j<=M;j+=i)if(!sp[j])sp[j]=i;}}
const edge=new Uint16Array(p.length), tmp=new Uint16Array(p.length);let prev=edge,next=tmp,len=0,best=-1,rec=[],hit=0,eligible=0,rank10=0;
for(let i=2;i+1<p.length&&p[i]<=N;i++){
const P=p[i],D=(p[i+1]-P)/2;
next[0]=(P-p[i-1])/2;let c=next[0]>1?0:-1;
for(let j=0;j<len;j++){let x=Math.abs(next[j]-prev[j]);next[j+1]=x;if(x>1)c=j+1;}
len++;[prev,next]=[next,prev];let R=0,S=0;
for(let j=0;j<=c;j++){const x=prev[j];R=Math.max(x,R-x);S+=x;}
if(R<2||D<=1)continue;
let F=a=>{for(let j=0;j<=c;j++)a=Math.abs(a-prev[j]);return a};
const h=F(D);if(h>=R)continue;eligible++;
for(let a=1;a<D;a++){
 const f=F(a);if(f<R)continue;
 hit++; const n=P+2*a,q=sp[n];if(q===n)throw Error('interior prime');
 let lo=0, hi=Math.min(i-1,p.length-i-1);
 const clear=K=>p[i-K]>n-2*q&&p[i+K]+2*(D-1)<n+2*q;
 if(!clear(0))continue;
 while(lo<hi){let m=(lo+hi+1)>>1;if(clear(m))lo=m;else hi=m-1;}
 if(lo>=10)rank10++;
 if(lo>best){best=lo;rec.push({P,Q:p[i+1],a,n,q,b:n/q,R,S,h,f,K:lo,left:p[i-lo],right:p[i+lo],pad:2*(D-1),prefix:[...prev.slice(0,c+1)],neighborLeft:p[i-lo-1],neighborRight:p[i+lo+1]});}
}}
return {eligible,hit,rank10,rec};
}
const t=scan(200000), b=t.rec.at(-1);
if(t.eligible!==11806||t.hit!==12094||t.rank10!==1177||b.K!==71||b.n!==197881)throw Error('census');
console.log(t);
```
