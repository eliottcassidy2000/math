# Collatz third fresh square join excluded through 72; landing 5 through 75

**Exact finite-depth result.** For the fixed genuine length-(32,32) pair, there is no third fresh raw-square join from a smaller positive source during the initial repeated 110 ascent through **72 reverse steps**, uniformly for all rungs k≥7. Landing 5 is excluded through **75**. Combined with [the later-block certificate](https://github.com/eliottcassidy2000/math/blob/6610e56ecb71de5d9506eb987185a5796a653db5/research/collatz-third-square-join-later-blocks-excluded-through-75.md), this leaves only landing 4 beyond 72 and through 75. This extends [the length-71 result](https://github.com/eliottcassidy2000/math/blob/946282321d399e0c2753d7e7677f83cfbb249bd9/research/collatz-third-square-join-exclusion-71-two-parity-fibers.md). No table seam is assumed, and no claim is made for other pairs, later landings or general Collatz.

## One seed throughout

The [marked-prefix engine](https://github.com/eliottcassidy2000/math/blob/b5dfbe1e93754fa23791bde9b5051b7cd79b505b/research/collatz-third-square-join-exclusion-65-marked-prefix.md) pins B to 30,838,685,117 modulo 3²² over the same Pell seed; this is a necessary projection. On these first-block landings j=4,5, write A=3^(j−1), D=2^j, and d=7,10 respectively. The landing is A B/D − d. After l reverse steps including h odd inverses the candidate is (A 2^l B − D b)/(D 3^h). The two b updates are 2b and 2b+3^h.

The [slope and positivity bound](https://github.com/eliottcassidy2000/math/blob/fac9dd3cedb92a8b33d7832809c85f8493f7000c/research/collatz-third-fresh-square-join-exclusion-69.md) applies to this fixed pair. At these horizons the only equality of terminal or continuation slopes would require length j, not any of the reported horizons, so no tie correction is needed. The code retains a branch only if even the smallest possible continuation slope at the maximum horizon is below 1. A branch already at a reported terminal level is tested before that pruning step.

One useful transfer from [Gilbreath's shared-phase cones](https://github.com/eliottcassidy2000/math/blob/3ef597c510837950f2734324bc508786f252a625/research/gilbreath-shared-mod3-mod5-top-cones-through-199999.md) is to carry the actual common ternary residue of the moving reverse vertex. When there are e known digits, a doubling keeps e and an odd inverse requires the digit 2 and spends one digit. After the last digit is spent, both transitions remain allowed: the unknown digits are not set to zero. This is exact for the pinned projection, not for the full Pell progression.

The raw square has numerator ca B/D − co, divided by 3^h, where ca=A(2^l+3^h) and co=b+d 3^h (positive in C++; the inherited JS uses its negative). The dyadic test uses the finite exact-rung windows and checks the stabilized residue, as in the pinned engine. The first prime bank uses a relaxation that projects the fixed integrality and dyadic clocks independently. The second bank takes the actual test tape, determines its common residue for v² modulo 3⁵, and then applies all gcd compatibilities between the two fixed exponent conditions, that ternary phase and each tested prime. The final bank inverts the **entire tape-dependent** ternary clock, not independent lifts at the primes, before reading each prime. For this exclusion it is enough that each surviving tape has a prime for which no compatible exponent works. The prime need not be shared between tapes.

## Ledger

| Landing | Exact length | Height/ternary | Dyadic | Cheap primes | Final local clock checked | Open |
|---|---:|---:|---:|---:|---:|---:|
| 4 | 72 | 832,749,317 | 52,496,425 | 589,265 | 1,103 | 0 |
| 5 | 72 | 326 | 24 | 0 | 0 | 0 |
| 5 | 73 | 2,953 | 299 | 9 | 0 | 0 |
| 5 | 74 | 3,305 | 324 | 3 | 0 | 0 |
| 5 | 75 | 3,684 | 350 | 4 | 0 | 0 |

At landing 4, 341,253 candidates fail coefficient prime-power factors, another 246,909 fail the compatible mod-3⁵ phase bank, and the last 1,103 all fail the full linked prime gate. The largest prime needed by that gate is 13,121. At landing 5, the lone length-74 factor veto precedes the cheap shared mod-3⁵ phase stage. The depth-70 counts exactly match the pinned proof; that layer is not a new theorem.

## Replay

Save the blocks as gate.cpp and filter.cjs. Run:
```sh
g++ -O3 -std=c++17 gate.cpp -o gate
./gate 72 72 1 3000 > landing4.txt
./gate 72 75 2 3000 > landing5.txt
node filter.cjs 75 30000 landing4.txt landing5.txt
```
C++ uses unsigned 128-bit arithmetic. The positive intercept bound is b≤(d+1)3^l, by the geometric sum in the recurrence, and h≤l−1. The direct additions therefore stay below 2¹²⁸ for these horizons. The modular powers of two in the square test use only the requested low bits, with the modulus width checked before shifting. Prime filters are exact integer arithmetic.

```cpp
#include <bits/stdc++.h>
using namespace std;
using u128=__uint128_t;
u128 H[90];
uint64_t small3[30];
string dec(u128 x){string s; do{s+=char('0'+x%10);x/=10;}while(x);reverse(s.begin(),s.end());return s;}
int v2(u128 x){uint64_t lo=x;return lo?__builtin_ctzll(lo):64+__builtin_ctzll((uint64_t)(x>>64));}
int mi(int x,int m){x%=m;return x<0?x+m:x;}
struct Prime{int p; vector<int>x; vector<uint8_t>s;};
vector<Prime> primes;
struct Gate {int p; vector<uint8_t> good;};
struct Stat{uint64_t height=0,dyad=0,bank=0;};
int maxL, minL,j,g,d; bool go[86][86]; u128 D,A;
Stat stat[86];
vector<Gate> bank[86][86];
const uint64_t P=14755320499ULL,J=3486784401ULL,K=92064214136ULL;
bool square2(u128 ca,u128 negco,u128 h3){
 int v=v2(negco),t0=21-j,tk=max(t0,3*max(7,(v+j+5)/3)-j);
 for(int t=t0;t<=tk;t+=3){int N=t+3;assert(N<128);
  u128 val=((ca<<t)-negco)&((u128(1)<<N)-1);
  if(!val)return true;
  int w=v2(val);
  if(!(w&1) && (((val>>w)*h3)&((1<<min(3,N-w))-1))==1)return true;
 }
 return false;
}
void prebank(int l,int h){
 auto & out=bank[l][h];if(!out.empty()) return;
 u128 ca=A*((u128(1)<<l)+H[h]);
 for(auto & v:primes){int p=v.p, fp=(uint64_t)(H[h]%p)*(uint64_t)(D%p)%p*(P%p)%p;
 int a=(8*J%p)*(uint64_t)(ca%p)%p*fp%p, b=(uint64_t)(ca%p)*(K%p)%p*fp%p, w=(uint64_t)(D%p)*(P%p)%p*fp%p;
 vector<uint8_t> good(p);for(int i=0;i<p;i++)for(int x:v.x)if(v.s[mi((a*x+b-w*i)%p,p)]){good[i]=1;break;}
 if(find(good.begin(),good.end(),0)!=good.end())out.push_back({p,move(good)});
 }
 if(out.empty())out.push_back({1,{1}});
}
void dfs(int l,int h,u128 b,uint64_t z,int e){
 if(l>=minL && (A<<l)<D*H[h]){
  auto & S=stat[l];++S.height;
  u128 co=b+d*H[h], ca=(A<<l)+A*H[h];
  if(square2(ca,co,H[h])){
   ++S.dyad;
   if(bank[l][h].empty())prebank(l,h);
   bool pass=true;
   for(auto & t:bank[l][h])if(!t.good[co%t.p]){pass=false;break;}
   if(pass){++S.bank;cout<<j<<" "<<l<<" "<<h<<" "<<dec(b)<<" "<<dec(ca)<<" "<<dec(co)<<"\n";}
  }
 }
 if(l==maxL || !go[l][h])return;
 if(!e){dfs(l+1,h,b*2,0,0);dfs(l+1,h+1,b*2+H[h],0,0);return;}
 uint64_t m=small3[e],w=2*z;if(w>=m)w-=m;
 dfs(l+1,h,b*2,w,e);
 if(z%3==2)dfs(l+1,h+1,b*2+H[h],(w-1)/3,e-1);
}
int main(int argc,char**argv){
 minL=atoi(argv[1]);maxL=atoi(argv[2]);int r=atoi(argv[3]);int pmax=atoi(argv[4]);assert(maxL<=76);
 H[0]=1;for(int i=1;i<=maxL+2;i++)H[i]=3*H[i-1];
 for(int i=0;i<30;i++){small3[i]=1;for(int k=0;k<i;k++)small3[i]*=3;}
 const uint64_t E[]={4920977179ULL,13043710528ULL,5666050279ULL,12298637428ULL};
 const int ES[]={23573,64920,89109,130456};
 for(int p=5;p<=pmax;p+=2){bool pr=true;for(int i=3;i*i<=p;i+=2)if(p%i==0){pr=false;break;}if(!pr)continue;
  vector<uint8_t>s(p);for(int i=0;i<p;i++)s[i*i%p]=1;
  vector<int> xs,full;int u=1,v=1;do{full.push_back(v*v%p);int a=(5*u+12*v)%p; v=(2*u+5*v)%p;u=a;}while(u!=1||v!=1);
  int n=full.size(),m1=gcd((uint64_t)n,P-1),m2=gcd(n,131072);
  for(int i=0;i<n;i++)if(any_of(begin(E),end(E),[&](auto x){return x%m1==i%m1;})&&any_of(begin(ES),end(ES),[&](int x){return x%m2==i%m2;}))xs.push_back(full[i]);
  sort(xs.begin(),xs.end());xs.erase(unique(xs.begin(),xs.end()),xs.end());
  primes.push_back({p,move(xs),move(s)});
 }
 sort(primes.begin(),primes.end(),[](auto&a,auto&b){return pair{a.x.size(),a.p}<pair{b.x.size(),b.p};});
 j=3+r; g=2+r;d=r==1?7:10; D=u128(1)<<j; A=H[g];
 for(int l=1;l<=maxL;l++)for(int h=0;h<=l;h++)go[l][h]=(A<<maxL)<D*H[h+maxL-l];
 uint64_t M=small3[g+22],y=(uint64_t)(A*30838685117ULL%M);
 for(int i=0;i<j;i++)y=(y+(y&1)*M)/2;
 y=(y+M-d)%M;
 dfs(1,0,2*d,2*y%M,g+22);
 for(int l=minL;l<=maxL;l++)cerr<<j<<" "<<l<<" "<<stat[l].height<<" "<<stat[l].dyad<<" "<<stat[l].bank<<"\n";
}

```

```js
const J=3n**20n,R=2944409909n,K=92064214136n,P=14755320499n,offset=P*R-K;
const mod=(x,m)=>(x%m+m)%m;
const inv=(x,m)=>{let a=mod(x,m),b=m,u=1n,v=0n;while(b){const q=a/b;[a,b,u,v]=[b,a%b,v,u-q*v];}if(a!==1n)throw Error('inverse');return mod(u,m);};
const pp=(p,e)=>p**BigInt(e),powmod=(a,b,p)=>{let z=1n;for(a=mod(a,p);b;b>>=1n,a=a*a%p)if(b&1n)z=z*a%p;return z;};
const primes=Array.from({length:10003},(_,i)=>i).filter(i=>i>2&&i%2&&Array.from({length:Math.floor(Math.sqrt(i))-2},(_,d)=>d+3).every(d=>i%d));
function tri(d,h,g,a,b){
 const e=h-g-20;
 if(e<=0)return true;
 const H=pp(3n,e),t=mod((-a*R-b)/pp(3n,20+g)*inv(a/pp(3n,g),H),H);
 let q=mod((offset/J+P*t)*inv(8n,H),H),v=0;
 if(!q)return true;
 while(q%3n===0n){q/=3n;v++;}
 return !(v%2)&&q%3n===1n;
}
const factors=new Map();
function getFactors(l,h){
 const key=l+','+h;if(factors.has(key))return factors.get(key);
 let n=pp(2n,l)+pp(3n,h),fs=[];
 for(let x of primes){if(x===3)continue;let p=BigInt(x);if(n%p)continue;let e=0;while(n%p===0n){e++;n/=p;}fs.push([p,e]);}
 if(l===51&&h===33)fs.push([308219n,1],[3620273887n,1]); factors.set(key,fs);return fs;
}

const mul=([u,v],[x,y],p)=>[mod(u*x+6n*v*y,p),mod(u*y+v*x,p)];
const pow=(a,n,p)=>{let r=[1n,0n];for(;n;n>>=1n,a=mul(a,a,p))if(n&1n)r=mul(r,a,p);return r;};
const unit=[5n,2n],S=[1n,1n],key=x=>x.join(',');

const n0=P-1n;
const E=[4920977179n,13043710528n,5666050279n,12298637428n];
function assert(x){if(!x)throw Error("certificate check failed");}
function prime(p){if(p<2n)return false;for(let d=2n;d*d<=p;d++)if(p%d===0n)return false;return true;}
const divs=[2n,3n,1523n,1614721n];
assert(prime(P)&&divs.every(prime)&&divs.reduce((x,y)=>x*y,1n)===n0);
assert(key(pow(unit,n0,P))==="1,0"&&divs.every(p=>key(pow(unit,n0/p,P))!=="1,0"));
const st=E.map(e=>mul(S,pow(unit,e,P),P));
assert(new Set(st.map(key)).size===4&&st.every(([u,v])=>v*v%P===7090758744n&&u!==0n));
assert([308219n,3620273887n].every(prime));
const M2=2n**18n,Ms=131072,SS=mod(-K/8n*inv(J,M2),M2),ES=[];
for(let i=0,x=S;i<Ms;i++,x=mul(x,unit,M2))if(x[1]*x[1]%M2===SS)ES.push(i);
assert(ES.join() === '23573,64920,89109,130456');
assert(key(pow(unit,BigInt(Ms),M2))==='1,0');
const gd=(a,b)=>b?gd(b,a%b):a;

const bank=[];
for(let z of primes){if(z===3||z>3000)continue;const p=BigInt(z);
 let x=S,d=0, rows=[];const sq=new Uint8Array(z);
 for(let i=0;i<z;i++)sq[i*i%z]=1;
 do {rows.push(Number(x[1]*x[1]%p));x=mul(x,unit,p);d++;}while(key(x)!==key(S));
 const g=gd(d,Number(n0)),g2=gd(d,Ms);
 const xs=[...new Set(rows.filter((_,e)=>E.some(r=>Number(r%BigInt(g))===e%g)&&ES.some(r=>r%g2===e%g2)))];
 bank.push([p,z,sq,xs]);
}
bank.sort((a,b)=>a[3].length-b[3].length||a[1]-b[1]);
function check(t){
 const [j,l,h,c,w,k,cas,cos]=t,ca=BigInt(cas),co=BigInt(cos),H=pp(3n,h),D=pp(2n,j),g=Math.floor(j/3)*2+j%3;
 if(!tri(D,h,g,ca,D*co)) return 'T';
 for(const [p,e] of getFactors(l,h)){let n=co,f=0;while(f<e&&n%p===0n){f++;n/=p;}
 if(f<e&&(f%2||powmod(n*H,(p-1n)/2n,p)!==1n))return 'F'+p;}
 const F=H*D*P,U=8n*J*ca,V=ca*K+D*co*P;
 for(const [p,z,sq,xs] of bank){
 const c0=Number(mod(V*F,p)),c1=Number(mod(U*F,p));
 if(!xs.some(x=>sq[(c1*x+c0)%z]))return 'P'+p;
 }
 return 'open';
}

const MOD3=243n, bank3=new Map();
let l3=0;
for(let x=S;;){const q=Number(x[1]*x[1]%MOD3);if(!bank3.has(q))bank3.set(q,[]);bank3.get(q).push(l3++);x=mul(x,unit,MOD3);if(key(x)===key(S))break;}
function test3(t,ub){
 const [j,l,h,c,w,k,cas,cos]=t,ca=BigInt(cas),co=BigInt(cos),H=pp(3n,h),D=pp(2n,j),g=Math.floor(j/3)*2+j%3;
 if(h<20+g+5)return null;
 const dt=pp(3n,20+g),t3=mod(-(ca*R+D*co)/dt*inv(ca/pp(3n,g),MOD3),MOD3),v3=Number(mod((offset/J+P*t3)*inv(8n,MOD3),MOD3)),ES3=bank3.get(v3)||[];
 const F=H*D*P,U=8n*J*ca,V=ca*K+D*co*P;
 for(let z of primes){if(z===3||z>ub)continue;const p=BigInt(z);
 let x=S,d=0,rows=[];const sq=new Uint8Array(z);
 for(let i=0;i<z;i++)sq[i*i%z]=1;
 const c0=Number(mod(V*F,p)),c1=Number(mod(U*F,p));
 do {if(sq[(c1*Number(x[1]*x[1]%p)+c0)%z])rows.push(d);x=mul(x,unit,p);d++;}while(key(x)!==key(S));
 const g1=gd(d,Number(n0)),g2=gd(d,Ms),g3=gd(d,l3),g13=gd(g1,g3);
 const pass=rows.some(e=>ES.some(r=>r%g2===e%g2)&&E.some(r=>Number(r%BigInt(g1))===e%g1&&ES3.some(s=>s%g3===e%g3&&s%g13===Number(r%BigInt(g13)))));
 if(!pass)return z;
 }
 return null;
}


const v_mod=(v,n)=>(v%n+n)%n;
const v_mul=([u,v],[x,y],p)=>[v_mod(u*x+6n*v*y,p),v_mod(u*y+v*x,p)];
const v_pow=(b,e,p)=>{let z=[1n,0n];for(;e;e>>=1n,b=v_mul(b,b,p))if(e&1n)z=v_mul(z,b,p);return z;};
const v_U=[5n,2n],v_S=[1n,1n];
function v_ballot(x,h){
 const M=3n**BigInt(h),W=v_pow(v_U,6n,M);let rows=[];
 for(let r=0;r<6;r++){
  let z=v_mul(v_S,v_pow(v_U,BigInt(r),M),M),base=r%3===2?3:2,q=3n**BigInt(Math.min(base,h));
  if(v_mod(z[1]*z[1]-x,q))continue;
  let n=BigInt(r),d=6n,v_J=W;
  for(let i=base;i<h;i++){
   q*=3n;
   const z1=v_mul(z,v_J,M),cand=[z,z1,v_mul(z1,v_J,M)];
   const a=cand.findIndex(v=>!v_mod(v[1]*v[1]-x,q));
   if(a<0)throw Error("nonunique lift");
   z=cand[a];n+=BigInt(a)*d;d*=3n;v_J=v_pow(v_J,3n,M);
  }
  rows.push([n,d]);
 }
 return rows;
}
const v_P=14755320499n,v_J=3n**20n,v_K=92064214136n,v_R=2944409909n;
const v_E=[4920977179n,13043710528n,5666050279n,12298637428n];
const v_ES=[23573n,64920n,89109n,130456n];
const v_gcd=(a,b)=>b?v_gcd(b,a%b):a;
const v_inv=(a,m)=>{let b=m,u=1n,v=0n;for(a=v_mod(a,m);b;){const q=a/b;[a,b]=[b,a%b];[u,v]=[v,u-q*v];}if(a!==1n)throw Error('v_inv');return v_mod(u,m);};
function v_classes(t){
 const [j,l,h,c,w,k,caa,coo]=t, ca=BigInt(caa),co=BigInt(coo), H=3n**BigInt(h),D=2n**BigInt(j),g=BigInt(2*Math.floor(j/3)+j%3),Q=3n**(BigInt(h)-g-20n);
 const dt=v_J*3n**g;if((ca*v_R+D*co)%dt)throw Error('census');
 const z=v_mod(-(ca*v_R+D*co)/dt*v_inv(ca/3n**g,Q),Q);
 const x=v_mod(((v_P*v_R-v_K)/v_J+v_P*z)*v_inv(8n,Q),Q);
 return [D*H*v_P,8n*v_J*ca,ca*v_K+D*co*v_P,v_ballot(x,Number(BigInt(h)-g-20n)),x.toString(),Q.toString()];
}


function exactVeto(t, ceiling){
 const [F,A,B,phase]=v_classes(t);
 if(!phase.length)return "phase";
 const same=(a,m,b,n)=>(a-b)%v_gcd(m,n)===0n;
 for(const p of primes){if(p===3||p>ceiling)continue;const P=BigInt(p),sq=new Uint8Array(p);for(let x=0;x<p;x++)sq[x*x%p]=1;
 const d=sq[6%p]?p-1:p+1,D=BigInt(d),g1=Number(v_gcd(D,v_P-1n)),g2=Number(v_gcd(D,131072n));
 const a=Number(v_mod(A*F,P)),b=Number(v_mod(B*F,P));let x=1,y=1,pass=false;
 for(let e=0;e<d;e++){const z=BigInt(e);if(sq[(a*y*y+b)%p]&&phase.some(([s,m])=>same(z,D,s,m)&&v_E.some(r=>same(s,m,r,v_P-1n)&&Number(r%BigInt(g1))===e%g1&&v_ES.some(t=>Number(t%BigInt(g2))===e%g2&&same(s,m,t,131072n)&&same(r,v_P-1n,t,131072n))))){pass=true;break;}[x,y]=[(5*x+12*y)%p,(2*x+5*y)%p];}
 if(!pass)return String(p);
 }
 return "open";
}

const fs=require('fs'), rl=require('readline');
const limit=Number(process.argv[2]), pmax=Number(process.argv[3]);
for(let p=10003;p<=pmax;p+=2)if(prime(BigInt(p)))primes.push(p);
const phaseCache=new Map();
const replayP=[];
for(const p of primes){
 if(p===3||p>3000)continue;
 const modp=BigInt(p),sq=new Uint8Array(p), vv=[];
 for(let i=0;i<p;i++)sq[i*i%p]=1;
 let x=1,y=1,e=0;
 do{vv.push(y*y%p);[x,y]=[(5*x+12*y)%p,(2*x+5*y)%p];e++;}while(x!==1||y!==1);
 const g1=gd(e,Number(n0)),g2=gd(e,Ms),g3=gd(e,l3);
 const a=gd(Number(n0),l3),b=gd(Ms,l3),c=gd(Number(n0),Ms);
 replayP.push({p,modp,sq,vv,g1,g2,g3,a,b,c});
}
const sets=x=>{
 if(phaseCache.has(x))return phaseCache.get(x);
 let best=[],bs=bank3.get(x)??[];
 for(let q of replayP){
  const {p,modp,sq,vv,g1,g2,g3,a,b,c}=q, ok=new Uint8Array(vv.length);
  for(const w of E.map(Number))for(const t of ES)if(w%c===t%c)for(const s of bs)
   if(w%a===s%a&&t%b===s%b)for(let i=s%g3;i<vv.length;i+=g3)
     if(w%g1===i%g1&&t%g2===i%g2)ok[i]=1;
  best.push([p,modp,sq,[...new Set(vv.filter((x,i)=>ok[i]))]]);
 }
 best.sort((a,b)=>a[3].length-b[3].length||a[0]-b[0]);phaseCache.set(x,best);return best;
}
function filters(t){
 const [j,l,h,c,w,k,cas,cos]=t, ca=BigInt(cas),co=BigInt(cos),H=pp(3n,h),D=pp(2n,j),g=j-1;
 for(const [p,e] of getFactors(l,h)){let n=co,f=0;while(f<e&&n%p===0n){f++;n/=p;}
   if(f<e&&(f%2||powmod(n*H,(p-1n)/2n,p)!==1n))return 'factor';
 }
 if(h<20+g+5)return 'pass';
 const dt=pp(3n,20+g);if((ca*R+D*co)%dt)throw Error("bad dt");
 const t3=mod(-(ca*R+D*co)/dt*inv(ca/pp(3n,g),MOD3),MOD3);
 const v3=Number(mod((offset/J+P*t3)*inv(8n,MOD3),MOD3));
 const F=H*D*P,U=8n*J*ca,V=ca*K+D*co*P;
 for(const [p,modp,sq,xs] of sets(v3)){
  const c0=Number(mod(V*F,modp)),c1=Number(mod(U*F,modp));
  if(!xs.some(x=>sq[(c1*x+c0)%p]))return 'ternary-bank';
 }
 return 'pass';
}
(async()=>{
 const paths=process.argv.slice(4),ledger={};
 for(const file of paths){
  for await (const line of rl.createInterface({input:fs.createReadStream(file),crlfDelay:Infinity})){
   const [j,l,h,b,ca,co]=line.split(' ');if(!co||+l>limit)continue;
   const t=[+j,+l,+h,'','',7,ca,'-'+co], key=j+','+l;
   const q=ledger[key]??(ledger[key]={input:0,factor:0,'ternary-bank':0,exact:{},open:0});
   q.input++;const f=filters(t);if(f!=='pass'){q[f]++;continue;}
   const z=exactVeto(t,pmax);
   if(z==='open'){q.open++; console.log('OPEN',line);}
   else q.exact[z]=(q.exact[z]??0)+1;
  }
 }
 console.log(JSON.stringify(ledger));
})().catch(e=>{console.error(e);process.exitCode=1;});

```
