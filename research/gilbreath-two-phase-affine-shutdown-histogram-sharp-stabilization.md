# Affine alignments of Gilbreath’s normalized holes

In the [pure-dilation test](https://github.com/eliottcassidy2000/math/blob/7b9e447d820c4634632ded241a278fc1caa55d4d/research/gilbreath-two-phase-arbitrary-dilation-shutdown-sharp-stabilization.md), a nonzero shift a is compared to sa using the same normalized hole labels. Here allow b=sa+t with s nonzero, and count shutdowns only where both a and b are nonzero. These are alignments of normalized labels, not common physical starts.

| p mod 8 | Last exceptional prime for the full affine histogram | Largest stable shutdown count | Number of maximizing affine maps |
|---|---:|---:|---:|
| 1 | 653321 | 14 | 6 |
| 3 | 69379 | 3 | 6 |
| 5 | 526397 | 14 | 10 |
| 7 | 153343 | 4 | 1 |

Thus the four-hole class 7 admits a **unique** stable maximizing affine map: b=41−a. It shuts down four shifts, twice the best pure dilation. In class 1 all six maximizers are translated reversals. The pure-dilation last exception 25307 is not the affine stabilization threshold.

## Full distribution after the class cutoff

Each entry gives “shutdowns : how many affine maps”. Omitted values have zero count.

* Class 1: 5:1; 7:3; 8:371; 9:35p−6978; 10:p²−216p+27308; 11:180p−34885; 12:14028; 13:146; 14:6.
* Class 3: 0:p²−57p+1418; 1:56p−2774; 2:1350; 3:6.
* Class 5: 5:1; 8:390; 9:35p−6977; 10:p²−216p+27252; 11:180p−34872; 12:14093; 13:103; 14:10.
* Class 7: 0:p²−71p+2090; 1:70p−4106; 2:2013; 3:2; 4:1.

For example at the class-7 cutoff 153343 itself, the deviations from the stable polynomial at shutdown counts 0,1,2,3 are −2,+6,−6,+2. The replay checks the nonzero deviations at every last exceptional prime.

## From a stock of holes to a weighted line arrangement

For each shift x let F(x) be its forbidden mask, zero off the finite stock of rational addresses. Write I(x) for the indicator that its mask is full, and write B=2ΣI(x). For an affine bijection a↦b, summing I(a)+I(b) over the field gives B. When both coordinates are nonzero, correct that sum at a stock pair (a,b) by 1[F(a)∪F(b) is full]−I(a)−I(b). This is a weighted point of weight ±1 whenever nonzero. The excluded zero cases are exactly the points (0,b) of weight −I(b) and (a,0) of weight −I(a). The resulting score on b=sa+t is B plus the sum of its point weights. The exceptional point counts in the four classes are 215, 56, 215, 70.

Compute intersections from pairs of points with different x and different y, since only finite nonzero slopes are allowed. The actual score on each intersecting line uses each point once, even when multiple pairs generate the line. Singleton-line counts follow by incidence: each point is on p−1 eligible lines, so subtract all its incidences in the intersection census. The remaining lines carry score B. This produces the full histogram rather than just the extremizers.

For p>438 no two distinct stock coordinates merge. An extra intersection between rational line arrangements can then arise only when an originally noncollinear triple whose coordinates are pairwise distinct in each axis becomes collinear mod p. Conversely if none of these determinants vanish, lines with at least two points and their entire signed incidence lists match the rational census. Clear all denominators by a common scale (60,12,60,84 respectively), then factor the nonzero determinant integers and keep only primes in the appropriate class. The largest such primes are the four displayed cutoffs. Direct modular evaluation verifies that the signed histogram really changes at each, so cancellations do not weaken the bound. This is a finite residue result, not a count of actual prime packets.

```js
const H=[[0,0,2,9,17,17],[0,2,2,9,17,17]],R=[[51,65,75,87,95],[51,65,75,87,87]];
const ds={1:[6,2],3:[8,4],5:[2,6],7:[4,8]};
const g=(a,b)=>b?g(b,a%b):a<0n?-a:a;
const f=(a,b=1n)=>{if(b<0n){a=-a;b=-b;}const d=g(a,b);return [a/d,b/d];};
const add=([a,b],[c,d])=>f(a*d+b*c,b*d), sub=([a,b],[c,d])=>f(a*d-b*c,b*d), mult=([a,b],[c,d])=>f(a*c,b*d), div=([a,b],[c,d])=>f(a*d,b*c);
const ZERO=[0n,1n];
function stock(m){
 const D=ds[m],d=Math.min(...D),all=(1<<d)-1,F=new Map();
 for(let i=0;i<2;i++)for(const [j,b] of H[i].map((b,j)=>[j,b]).concat(R[i].map((b,j)=>[6-D[i]+j,b]))){
  for(let t=6-d;t<=5;t++)if(j!==t){const s=f(BigInt(35-b),BigInt(j-t));F.set(s.join("/"),(F.get(s.join("/"))??0)|(1<<(t-6+d)));}
 }
 const p=[...F].map(([x,v])=>[x.split("/").map(BigInt),v]);
 const L=[];const B=p.filter(([,v])=>v===all);
 for(const [a,u] of p)for(const [b,v] of p){const e=Number((u|v)===all)-Number(u===all)-Number(v===all);if(e)L.push([a,b,e]);}
 for(const [a] of B)L.push([a,ZERO,-1],[ZERO,a,-1]);
 return {L,p,base:2*B.length};
}
function price(m){
 const {L,p,base}=stock(m),S=new Map();
 for(let i=0;i<L.length;i++)for(let j=0;j<i;j++){
  const [a,b]=L[i],[c,d]=L[j],x=sub(a,c),y=sub(b,d);
  if(!x[0]||!y[0])continue;
  const s=div(y,x),t=sub(b,mult(s,a));const k=[s,t].map(x=>x.join("/")).join(",");
  if(!S.has(k))S.set(k,new Set());
  S.get(k).add(i);S.get(k).add(j);
 }
 const A=[...S].map(([k,v])=>[k,base+[...v].reduce((s,i)=>s+L[i][2],0),v.size]);
 let mx=Math.max(base,...A.map(x=>x[1])),mn=Math.min(base,...A.map(x=>x[1]));
 const histogram={};for(const [k,v,n] of A)histogram[v]=(histogram[v]??0)+1;
 return {m,n:p.length,L:L.length,S:S.size,mx,mn,hi:A.filter(x=>x[1]===mx),lo:A.filter(x=>x[1]===mn),histogram};
}
const factorCache=new Map();function fp(x){if(factorCache.has(x))return factorCache.get(x);const n=x,T=[];for(let d=2;d*d<=x;d+=(d===2?1:2))if(x%d===0){T.push(d);while(x%d===0)x/=d;}if(x>1)T.push(x);factorCache.set(n,T);return T;}
function exceptional(m){
 const {L}=stock(m);let K=1n;
 for(const [a,b] of L)for(const [,d] of [a,b])K=K*d/g(K,d);
 const P=L.map(([a,b,e])=>[Number(a[0]*(K/a[1])),Number(b[0]*(K/b[1])),e]);
 const U=new Set();let bound=0;
 for(let i=2;i<P.length;i++)for(let j=1;j<i;j++)for(let k=0;k<j;k++){
  const [x,y]=P[i],[a,b]=P[j],[c,d]=P[k];
  if(x===a||x===c||a===c||y===b||y===d||b===d)continue;
  const q=Math.abs((x-a)*(y-d)-(x-c)*(y-b));
  if(q){U.add(q);bound=Math.max(bound,q);}
 }
 const primes=new Set();for(const q of U)for(const p of fp(q))if(p>438&&p%8===m)primes.add(p);
 return {m,K:String(K),n:U.size,bound,primes:[...primes].sort((a,b)=>b-a)};
}

const mod=(a,p)=>(a%p+p)%p;
function inverse(x,p){let a=x,b=p,u=1,v=0;while(b){let q=Math.floor(a/b);[a,b]=[b,a-q*b];[u,v]=[v,u-q*v];}if(a!==1)throw Error('inverse');return mod(u,p);}
function hist(m,p=0){
 const {L,base}=stock(m),S=new Map();
 const P=p?L.map(([a,b,e])=>[mod(Number(a[0])*inverse(Number(a[1]),p),p),mod(Number(b[0])*inverse(Number(b[1]),p),p),e]):L;
 for(let i=0;i<P.length;i++)for(let j=0;j<i;j++){
  let s,t,key;const [a,b]=P[i],[c,d]=P[j];
  if(p){if(a===c||b===d)continue;s=mod((b-d)*inverse(mod(a-c,p),p),p);t=mod(b-s*a,p);key=s*p+t;}
  else {const x=sub(a,c),y=sub(b,d);if(!x[0]||!y[0])continue;s=div(y,x);t=sub(b,mult(s,a));key=[s,t].map(x=>x.join("/")).join(",");}
  if(!S.has(key))S.set(key,new Set());S.get(key).add(i);S.get(key).add(j);
 }
 const C={},a1={},ml={};for(const [key,V] of S){let d=0;for(const j of V){const e=P[j][2];d+=e;a1[e]=(a1[e]??0)+1;}
   C[base+d]=(C[base+d]??0)+1; if(!ml[base+d])ml[base+d]=[];ml[base+d].push(key);}
 const result={};
 for(const e of [-1,1]){
   const hits=P.filter(x=>x[2]===e).length;
   const k=base+e;if(hits||C[k])result[k]=[0,hits,(C[k]??0)-(a1[e]??0)-hits];
 }
 for(const [k,v] of Object.entries(C))if(Number(k)!==base&&!(k in result))result[k]=[0,0,v];
 result[base]=[1,-1,0];for(const [k,v] of Object.entries(result))if(Number(k)!==base)for(let i=0;i<3;i++)result[base][i]-=v[i];
 if(p)return Object.fromEntries(Object.entries(result).map(([k,[a,b,c]])=>[k,a*p*p+b*p+c]).filter(([,v])=>v));
 return {result,high:ml[Math.max(...Object.keys(C).map(Number))],S:S.size};
}
const expected=[[1,{"5":[0,0,1],"7":[0,0,3],"8":[0,0,371],"9":[0,35,-6978],"10":[1,-216,27308],"11":[0,180,-34885],"12":[0,0,14028],"13":[0,0,146],"14":[0,0,6]},653321,{"10":-2,"11":6,"12":-6,"13":2}],[3,{"0":[1,-57,1418],"1":[0,56,-2774],"2":[0,0,1350],"3":[0,0,6]},69379,{"0":-2,"1":6,"2":-6,"3":2}],[5,{"5":[0,0,1],"8":[0,0,390],"9":[0,35,-6977],"10":[1,-216,27252],"11":[0,180,-34872],"12":[0,0,14093],"13":[0,0,103],"14":[0,0,10]},526397,{"9":2,"10":-6,"11":6,"12":-2}],[7,{"0":[1,-71,2090],"1":[0,70,-4106],"2":[0,0,2013],"3":[0,0,2],"4":[0,0,1]},153343,{"0":-2,"1":6,"2":-6,"3":2}]];
for(const [m,polynomial,p,change] of expected){
 const {L}=stock(m),zs=L.flatMap(([a,b])=>[a,b]);
 for(const [a,b] of zs)for(const [c,d] of zs)if((a*d-b*c)**2n>438n**2n)throw Error('shift collision bound');
 if(exceptional(m).primes[0]!==p||JSON.stringify(hist(m).result)!==JSON.stringify(polynomial))throw Error('rational census');
 const exact=hist(m,p),keys=new Set([...Object.keys(polynomial),...Object.keys(exact)]),diff={};
 for(const k of keys){const [a,b,c]=polynomial[k]??[0,0,0],d=(exact[k]??0)-(a*p*p+b*p+c);if(d)diff[k]=d;}
 if(JSON.stringify(diff)!==JSON.stringify(change))throw Error('last exceptional prime');
}

```
