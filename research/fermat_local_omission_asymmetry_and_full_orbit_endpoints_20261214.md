# Local Fermat omissions: four sharp orbit endpoints and constraints on the ten-cut gap

**Large-prime only.** Keep the twelve marked slots. Let c be the allowed loss on each critical lag-14 pair, relative to full-bank distance 136722. For s errors and e permanent erasures, c=136722−(2s+e+1). These conclusions are separate from the [mixed-prime staircase](https://github.com/eliottcassidy2000/math/blob/f10e1285e473577b32973ae75d070fbc43715c90).

| c | Maximum nonzero omissions | Orbits omitted, by smallest raw slot |
|---:|---:|---|
| 18 | 64 | 257 |
| 36 | 128 | 257, 13735 |
| 56 | 192 | 257, 13735, 353 |
| 76 | 256 | 257, 13735, 353, 3517 |

Slot 0 may also go. These maxima are exact for both the quotient and all 64 phases. Each complete rotation orbit has size 64 and pays its lag-h cut weight uniformly on every edge of lag h. The two cheapest lag-14 orbits weigh 18, and the next eight weigh 20. The total lag-14 budget 64c gives the matching upper bound at all four rows, including arbitrary nonsymmetric choices. The replay checks the secondary sag; notably **lag 2 also saturates** at c=76. At c=96, lag-14 counting would allow 320 nonzero omissions; pricing lag 14, lag 2 and lag 9 with weights **6,4,1** yields **at most 309**. Sort eligible slots by this combined physical cost and spend the shared budget at the cheapest possible rate. This extends [Gauss's secondary-lag principle](https://github.com/eliottcassidy2000/math/blob/d7823e5d0cd562e958239a2cb0f4ab3432c6a9c6/research/fermat_phase_mixed_staircase_secondary_lag_break_20261214.md) to the different, local lag-14 carrier.

## Capacity three: an unresolved pack must break all dihedral symmetry

The [one-below-ceiling gap](https://github.com/eliottcassidy2000/math/blob/5c4959de63da2c544e25e5457609c1dd57aca2e8/research/fermat_phase_one_below_physical_error_ceiling_20261214.md) asks for ten nonzero cuts at capacity three. Two exact negative subcases:

1. **Not all ten can have weight 18.** There are two 64-slot rotation orbits of minimum weight, with representatives 257 and 13735. Rotate one selected slot to its orbit representative. The anchored cap-three search on the remaining 127 minimum slots rules out both cases. The retained-slot restriction is deliberately dropped in this negative check.
2. **No invariant ten-set exists for any nontrivial dihedral symmetry.** Rotations act by multiplication by 4, and a reflection acts by k ↦ J/k where J=2/C0², C0=2^19 mod p. This reflects phase order since f(t)=f(2/t) for the large-prime square bit (2 is a square). Any nontrivial rotational stabilizer contains the half-turn k ↦ −k. The reflections split into two conjugacy classes, represented by J/k and 4J/k. Each has two fixed slots; a ten-set uses them both or neither, and using both exceeds the 192 total demand (their weights are 26,26 or 32,32 and eight other cuts cost at least 18 each). Thus test five two-slot orbits for each involution. Each orbit scores 0, 1, or 2 on an edge. Three threshold masks track current loads exactly and rule out every such packing. Again we allow all nonzero slots in this negative check. So any hypothetical ten-pack must have a full 128-element dihedral orbit, and at least one nonminimum cut.

These results do not assert that an asymmetric mixed-weight ten-pack is impossible. The verified one-below-ceiling numerical bracket stays unchanged.

## Replay

The three snippets check symmetry, minimum-only and then orbit endpoints.

```js

const p=274177,C0=524288%p,sq=new Uint8Array(p);
for(let i=0;i<p;i++)sq[i*i%p]=1;
const raw=Uint8Array.from(sq,(_,i)=>sq[((i+2)**2-2+p)%p]);
const C=[];for(let i=0,x=C0;i<64;i++,x=4*x%p)C.push(x);
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}
const L=new Uint32Array(p),H=new Uint32Array(p),W=new Uint8Array(p);
for(let k=1;k<p;k++){
 const bits=C.map(x=>raw[x*k%p]);
 let a=0,b=0;for(let i=0;i<64;i++)if(bits[i]!==bits[(i+14)&63]){if(i<32)a|=1<<i;else b|=1<<(i-32);}
 L[k]=a;H[k]=b;W[k]=pop(a)+pop(b);
}
const inv=new Uint32Array(p);inv[1]=1;
for(let k=2;k<p;k++)inv[k]=(p-Math.floor(p/k)*inv[p%k]%p)%p;
const R0=2*inv[C0]%p*inv[C0]%p;
const orbit=(k)=>{let a=k,m=k;for(let i=1;i<64;i++){a=4*a%p;m=Math.min(m,a);}return m;};
function solve(type){
 const bank=[],fixed=[];
 for(let k=1;k<p;k++){
  const j=type<0?p-k:(type===0?R0:4*R0)%p*inv[k]%p;
  if(k===j){fixed.push([k,W[k]]);continue;}
  if(j<k||W[k]+W[j]>60)continue;
  bank.push([k,j,L[k]|L[j],H[k]|H[j],L[k]&L[j],H[k]&H[j],W[k]+W[j]]);
 }
 bank.sort((x,y)=>x[6]-y[6]||x[0]-y[0]);
 let calls=0;
 function dfs(s,t,u,S,T,U,n,idx,w){
  calls++;if(n===0)return true;
  for(let i=idx;i<bank.length;i++){
   const [k,j,a,b,c,d,v]=bank[i];if(w+n*v>192)break;
   if((u&a)||(U&b)||(t&c)||(T&d))continue;
   if(dfs(s|a,t|(s&a)|c,u|(t&a)|(s&c),S|b,T|(S&b)|d,U|(T&b)|(S&d),n-1,i+1,w+v))return true;
  }
  return false;
 }
 // A 10-set has an even number of fixed points; the two reflection fixed points cost too much together.
 if(fixed.length!==0&&(fixed.length!==2||fixed[0][1]+fixed[1][1]+8*18<=192))throw Error("fixed point budget");
 if(dfs(0,0,0,0,0,0,5,0,0))throw Error("symmetric ten-set");
 return [type,bank.length,fixed,calls];
}
const sym=[-1,0,1].map(solve);
if(String(sym.map(x=>x[3]))!=='28097,36893,71765')throw Error('symmetry replay');
```

```js


function sqpow(a,n,p){let z=1%p;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;}
function board(p,o,n){
 const a=sqpow(2,sqpow(2,n-1,o),p),C=sqpow(2,2*n+3,p);
 return [a,C];
}
function bits(p,o,n,S){
 const [a,C]=board(p,o,n),F=(a*a+1)%p,r=new Uint32Array(Math.ceil(p/32));
 for(let k=0,x=(a+1)%p;k<p;k++,x=(x+C)%p)if(S[(x*x%p-F+p)%p])r[k>>5]|=1<<(k%32);
 return r;
}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}


const A=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961],B=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949];

function words(p,o,L,Q){
 const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
 return Array.from({length:L},(_,i)=>{const[a,C]=board(p,o,i+8),F=(a*a+1)%p;return Q.reduce((z,k,j)=>{const x=(a+1+C*k)%p;return z|(sq[(x*x%p-F+p)%p]<<j);},0);});
}
const w1=words(2521,1260,1260,A),w2=words(274177,128,64,B),W=[];
for(let i=0;i<w1.length;i++)for(let j=i%4;j<w2.length;j+=4)W.push(w1[i]|w2[j]<<A.length);
if(W.length!==20160||new Set(W).size!==W.length)throw Error("CRT");




const p=274177,sq=new Uint8Array(p),cs=[];
for(let i=0;i<p;i++)sq[i*i%p]=1;
for(let i=0,c=2**19%p;i<64;i++,c=4*c%p)cs.push(c);
const forced=[...B,133547,135026],hist=new Uint32Array(1025),in0=[];
function score(k){let v=0,C=0;for(let i=0;i<64;i+=4){let t=0;for(let j=0;j<4;j++){const x=(2+cs[i+j]*k)%p;t+=sq[(x*x-2+p)%p];}C+=t*(4-t);v+=t;}return [v*(64-v)-C,v,C];}
let max=-1,bests=[],minRaw=99;
for(let k=0;k<p;k++)if(!forced.includes(k)){
 const [w,v,C]=score(k);hist[w]++;
 if(w>max){max=w;bests=[];}if(w===max)bests.push([k,v,C]);
}
for(const k of forced)in0.push(score(k));
let histTop=[];for(let w=max;w>=max-18;w--)if(hist[w])histTop.push([w,hist[w]]);
const need=(s)=>{let d=1920*(2*s+1)-in0.reduce((s,w)=>s+w[0],0),m=0;for(let w=max;w>0;w--){if(d<=0)return m;let t=Math.min(hist[w],Math.ceil(d/w));d-=t*w;m+=t;}return Infinity;};

const R=[];
for(let k=1;k<p;k++){
 let V=cs.map(c=>{let a=(2+k*c)%p;return sq[(a*a-2+p)%p];});
 let a=0,b=0,n=0;
 for(let i=0;i<64;i++)if(V[i]!==V[(i+14)&63]){n++;if(i<32)a|=1<<i;else b|=1<<(i-32);}
 if(n===18)R.push([k,a,b,pop(a&0x55555555)+pop(b&0x55555555)]);
}
let out=[];
for(let k of [257,13735]){
 const Q=R.filter(x=>x[0]!==k),z=R.find(x=>x[0]===k);let calls=0;
 function solve(a,b,c,d,e,f,P,h,n){
  calls++;if(!n)return true;
  if(P.length<n)return false;
  let min0=12,min1=12;
  for(let i of P){min0=Math.min(min0,i[3]);min1=Math.min(min1,18-i[3]);}
  if(h+n*min0>96||18*(10-n)-h+n*min1>96)return false;
  for(let j=0;j+n<=P.length;j++){
   const [k,x,y,v]=P[j],C=c|(b&x),F=f|(e&y);
   if(solve(a|x,b|(a&x),C,d|y,e|(d&y),F,P.slice(j+1).filter(t=>!(C&t[1])&&!(F&t[2])),h+v,n-1))return true;
  }
  return false;
 }
 out.push([k,solve(z[1],0,0,z[2],0,0,Q,z[3],9),calls]);
}
if(JSON.stringify(out)!=='[[257,false,4887353],[13735,false,4940435]]')throw Error('minimum-only replay');

```

```js


function sqpow(a,n,p){let z=1%p;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;}
function board(p,o,n){
 const a=sqpow(2,sqpow(2,n-1,o),p),C=sqpow(2,2*n+3,p);
 return [a,C];
}
function bits(p,o,n,S){
 const [a,C]=board(p,o,n),F=(a*a+1)%p,r=new Uint32Array(Math.ceil(p/32));
 for(let k=0,x=(a+1)%p;k<p;k++,x=(x+C)%p)if(S[(x*x%p-F+p)%p])r[k>>5]|=1<<(k%32);
 return r;
}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}


const A=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961],B=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949];

function words(p,o,L,Q){
 const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
 return Array.from({length:L},(_,i)=>{const[a,C]=board(p,o,i+8),F=(a*a+1)%p;return Q.reduce((z,k,j)=>{const x=(a+1+C*k)%p;return z|(sq[(x*x%p-F+p)%p]<<j);},0);});
}
const w1=words(2521,1260,1260,A),w2=words(274177,128,64,B),W=[];
for(let i=0;i<w1.length;i++)for(let j=i%4;j<w2.length;j+=4)W.push(w1[i]|w2[j]<<A.length);
if(W.length!==20160||new Set(W).size!==W.length)throw Error("CRT");




const p=274177,sq=new Uint8Array(p),cs=[];
for(let i=0;i<p;i++)sq[i*i%p]=1;
for(let i=0,c=2**19%p;i<64;i++,c=4*c%p)cs.push(c);
const forced=[...B,133547,135026],hist=new Uint32Array(1025),in0=[];
function score(k){let v=0,C=0;for(let i=0;i<64;i+=4){let t=0;for(let j=0;j<4;j++){const x=(2+cs[i+j]*k)%p;t+=sq[(x*x-2+p)%p];}C+=t*(4-t);v+=t;}return [v*(64-v)-C,v,C];}
let max=-1,bests=[],minRaw=99;
for(let k=0;k<p;k++)if(!forced.includes(k)){
 const [w,v,C]=score(k);hist[w]++;
 if(w>max){max=w;bests=[];}if(w===max)bests.push([k,v,C]);
}
for(const k of forced)in0.push(score(k));
let histTop=[];for(let w=max;w>=max-18;w--)if(hist[w])histTop.push([w,hist[w]]);
const need=(s)=>{let d=1920*(2*s+1)-in0.reduce((s,w)=>s+w[0],0),m=0;for(let w=max;w>0;w--){if(d<=0)return m;let t=Math.min(hist[w],Math.ceil(d/w));d-=t*w;m+=t;}return Infinity;};

const raw=Uint8Array.from({length:p},(_,x)=>sq[((2+x)**2-2+p)%p]);
const D=Array.from({length:33},(_,h)=>{let a=0,r=4**0;for(let i=0;i<h;i++)r=4*r%p;for(let j=0,k=0;j<p;j++,k=(k+r)%p)a+=raw[j]^raw[k];return a;});
const seen=new Uint8Array(p),orb=[];
for(let k=1;k<p;k++)if(!seen[k]){
 let part=[],s=k;do{seen[s]=1;part.push(s);s=4*s%p;}while(s!==k);
 let W=part.map(a=>raw[cs[0]*a%p]),Q=Array.from({length:33},(_,h)=>W.reduce((s,b,i)=>s+(b^W[(i+h)&63]),0));
 orb.push([k,Q[14],Q,part.some(x=>forced.includes(x))]);
}
orb.sort((a,b)=>a[1]-b[1]||a[0]-b[0]);


const prefix=[257,13735,353,3517],cap=[18,36,56,76],slack=[26,16,8,0];
let outcome=[];
for(let r=1;r<=4;r++){
 const pick=prefix.slice(0,r).map(k=>orb.find(z=>z[0]===k));
 if(pick.some(x=>x[3])||pick.reduce((s,x)=>s+x[1],0)!==cap[r-1])throw Error("orbit inventory");
 const cheapest=orb.filter(x=>!x[3]).slice(0,r).reduce((s,x)=>s+x[1],0);
 if(cheapest!==cap[r-1]||orb.some(x=>x[3]&&x[1]<=20))throw Error("count optimality");
 let gap=Infinity;for(let h=1;h<=32;h++)if(h!==14)gap=Math.min(gap,D[h]-D[14]+cap[r-1]-pick.reduce((s,x)=>s+x[2][h],0));
 if(gap!==slack[r-1])throw Error("secondary lag");
}
const X=orb.map(([k,w,Q,z])=>{let n=64;if(z){let j=k;do{if(forced.includes(j))n--;j=4*j%p;}while(j!==k);}return [6*Q[14]+4*Q[2]+Q[9],n];}).sort((a,b)=>a[0]-b[0]);
let B0=64*(6*96+4*(D[2]-D[14]+96)+(D[9]-D[14]+96)),m=0;
for(const [w,n] of X){let t=Math.min(n,Math.floor(B0/w));m+=t;B0-=t*w;if(t<n)break;}
if(m!==309)throw Error("weighted cap96");

```

## A named exclusion around the current nine-cut witness

Let W be Gauss's nine nonzero omissions 11009, 1028, 61814, 65085, 211140, 44701, 155884, 221904, 273107. No capacity-three ten-pack can retain three members of W. For each of the 84 triples from W, start with that triple and search for seven more cuts, with no restriction on whether the remaining six members of W can be selected. The search discards only cuts that hit a saturated named edge, exceed the remaining weight budget even using minimum weight for other positions, or cannot meet the even/odd parity budgets. Hence this is a full extension test of the 84 triples, not a claim that simple local swaps cannot work. It leaves ten-packs sharing at most two members of W unresolved.

Run the integer replay with argument `6`. In the last layer it exhausts 84 triples and 63,004,602 recursion calls without a witness. The earlier layers in the same program check larger overlaps as controls.

```cpp
#include <bits/stdc++.h>
using namespace std;
using ull=uint64_t;
struct C{int k,w,e;ull m;};
vector<C> all;
const ull EVEN=0x5555555555555555ULL;
vector<int> ka={11009,1028,61814,65085,211140,44701,155884,221904,273107};
set<int> kept={230600,211838,113579,173483,50230,213198,267043,42555,155399,94949,133547,135026};
vector<int> path;
long long calls=0, prefix=0;
bool go(ull a,ull b,ull c,int used,int even,int n,const vector<int>& P){
 calls++;
 if(!n)return true;
 if((int)P.size()<n)return false;
 int wMin=0;for(int i=0;i<n;i++)wMin+=all[P[i]].w;
 if(wMin+used>192)return false;
 int eMin=64,oMin=64;
 for(int ii:P){auto t=all[ii];eMin=min(eMin,t.e);oMin=min(oMin,t.w-t.e);}
 if(even+n*eMin>96||used-even+n*oMin>96)return false;
 for(int j=0;j+n<=(int)P.size();j++){
   auto x=all[P[j]];if(used+n*x.w>192)break;
   if(even+x.e>96||used-even+x.w-x.e>96)continue;
   ull A=a|x.m,B=b|(a&x.m),C=c|(b&x.m);
   path.push_back(x.k);
   if(n==1)return true;
   vector<int> Q;Q.reserve(P.size()-j-1);
   for(int k=j+1;k<(int)P.size();k++){
      auto y=all[P[k]];if(used+x.w+y.w+(n-2)*x.w>192)break;
      if((C&y.m)==0)Q.push_back(P[k]);
   }
   if(go(A,B,C,used+x.w,even+x.e,n-1,Q))return true;
   path.pop_back();
 }
 return false;
}
int main(int argc,char**argv){
 const int p=274177;vector<uint8_t> raw(p),sq(p);vector<int> cs(64);
 for(int i=0;i<p;i++)sq[(long long)i*i%p]=1;
 for(int i=0;i<p;i++)raw[i]=sq[((long long)(i+2)*(i+2)-2+p)%p];
 cs[0]=1<<19;cs[0]%=p;for(int i=1;i<64;i++)cs[i]=4*cs[i-1]%p;
 vector<ull> masks(p);vector<int> weights(p);
 for(int k=1;k<p;k++)if(!kept.count(k)){
  ull w=0;for(int j=0;j<64;j++)w|=(ull)raw[(ull)k*cs[j]%p]<<j;
  ull m=w^((w>>14)|(w<<50));int c=__builtin_popcountll(m);masks[k]=m;weights[k]=c;
  if(c<=30)all.push_back({k,c,__builtin_popcountll(m&EVEN),m});
 }
 sort(all.begin(),all.end(),[](C x,C y){return x.w<y.w||(x.w==y.w&&x.k<y.k);});
 int maxr=argc>1?atoi(argv[1]):4;
 for(int r=0;r<=maxr;r++){
 bool found=false;long long p0=prefix,c0=calls;
 for(int h=0;h<512&&!found;h++)if(__builtin_popcount(h)==r){
  ull a=0,b=0,c=0;int w=0,e=0;set<int> keep;path.clear();
  for(int j=0;j<9;j++)if(!(h>>j&1)){int k=ka[j];ull m=masks[k];c|=b&m;b|=a&m;a|=m;w+=weights[k];e+=__builtin_popcountll(m&EVEN);keep.insert(k);path.push_back(k);}
  vector<int>P;
  for(int i=0;i<(int)all.size();i++){auto x=all[i];if(w+x.w+r*18>192)break;if(!(x.m&c)&&!keep.count(x.k))P.push_back(i);}
  prefix++;
  if(go(a,b,c,w,e,r+1,P)){found=true;for(int k:path)cout<<k<<' ';cout<<endl;break;}
 }
 cerr<<"r="<<r<<" prefix="<<prefix-p0<<" calls="<<calls-c0<<" found="<<found<<endl;
 if(found)break;
 }
}
```
