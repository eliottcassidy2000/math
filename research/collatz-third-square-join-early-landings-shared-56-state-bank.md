# Third fixed-pair square join: a shared 56-state veto for the early landings

**The published (32,32) pair survives. A third fresh raw-square join from a smaller positive source is excluded through 75 reverse steps on its entire initial repeated 110 ascent, for every rung $k\ge7$.** The [69-layer proof](https://github.com/eliottcassidy2000/math/blob/fac9dd3cedb92a8b33d7832809c85f8493f7000c/research/collatz-third-fresh-square-join-exclusion-69.md) covers lower lengths and [the later-block certificate](https://github.com/eliottcassidy2000/math/blob/6610e56ecb71de5d9506eb987185a5796a653db5/research/collatz-third-square-join-later-blocks-excluded-through-75.md) covers all but landings 4 and 5 through 75. This note checks those two landings at each length 70–75. It does not settle other square pairs, later landings, general Collatz, or the next length.

## Two changes to the enumeration

The parameters and square test are exactly those in the [marked-prefix engine](https://github.com/eliottcassidy2000/math/blob/b5dfbe1e93754fa23791bde9b5051b7cd79b505b/research/collatz-third-square-join-exclusion-65-marked-prefix.md). At landing $j$ in {4,5} put $D=2^j$, $g=3,4$, $A=3^g$, $d=7,10$, respectively. The reverse state after $\ell$ steps with $h$ odd inverses is $(A\,2^\ell B+D c)/(D\,3^h)$. The fresh first inverse is even. Check the pinned ternary numerator residue after each odd inverse; even inverses inherit it. The modulus stops growing at $3^{g+22}$. Height and continuation pruning compare slopes, because the fixed pair has $B>2^{10^{14}}$ and all affine constants in these length-$\le75$ tests are below $2^{200}$ in magnitude. Slope equality would require the exponent of two to be j, which cannot hold in a terminal comparison here or in the continuation comparison to a target length at least 69.

**Suffix filter, not a seam.** Modulo $2^b$ the endpoint of a reverse path is determined by its last b inverses: each reverse rule has an even linear coefficient and an odd denominator. For landing 4 use $b=20$ and for landing 5 use $b=19$. At $k=7$, the landing modulo $2^b$ equals $A2^{21-j}-d$, since $m\equiv1\bmod8$; at every $k\ge8$ it equals $-d$. Thus the normalized square numerator's endpoint-minus-d residue must be square itself or become square after translation by $A2^{21-j}$. The two banks have 174,768 and 87,389 accepting residues, respectively. This independent suffix read is only a prescreen; every retained tape still takes the ordinary exact dyadic test over finite rungs and its stable tail.

**One branch across prime tests.** The Pell base clock has four integrality exponents mod $P-1$ and four projected dyadic exponents mod $2^{17}$. Parity compatibility leaves eight pairs. Append the exponent modulo 7 to get 56 states, with no table-seam hypothesis. For a prime $p\le1000$, enumerate the actual finite period of $(1+\sqrt6)(5+2\sqrt6)^e$ over the quadratic residue algebra. For each state, retain it only if one exponent residue in that period passes the raw square and agrees with all three labels modulo the appropriate gcds. Now intersect the state masks across the primes **before** reading the full ternary phase. Every genuine seed has one common state, so a zero mask rejects the tape. A nonzero mask does not show a common exponent exists: private digits are still relaxed. The final check is the existing exact ternary and linked prime veto bank, with a prime ceiling of 30000. Every remaining tape through 75 fails.

This connects the [Gilbreath shared-middle boxes](https://github.com/eliottcassidy2000/math/blob/07ba33e1b2af1650cec32e71e68ee2816303a5d8/research/fermat-gilbreath-shared-middle-parity-box-ceiling-replay.md), the [same-incidence crown ledger](https://github.com/eliottcassidy2000/math/blob/f3c847ab11b546c293a179300cf17b8e40e949ea/research/gilbreath-thirteen-wheel-capacity-195-named-deficit-ledger.md), and the [shtuka shared-digit tree](https://github.com/eliottcassidy2000/math/blob/9eea732e7156c29d07722866a385f3e02186ab9b/research/collatz-common-exponent-shared-digit-tree-and-cycle-tests.md): the operation retained is intersection on a named interface, not the product of separate yes/no answers. Here the interface is finite and covers the unmarked seeds too. The [Moore singleton veto](https://github.com/eliottcassidy2000/math/blob/04c6e12f6af8bbc6bcad57122157b43f09981f93/research/moore57-mixed-four-shore-singleton-neighborhood-veto.md) uses the same retention in the other direction, applying both modular and integral tests to one supported row.

## Ledger

| Length | height/ternary (4; 5) | dyadic (4; 5) | common small-prime mask survivors | full-phase visits | unresolved |
|---:|---:|---:|---:|---:|---:|
| 69 | 52751043; 23 | 2772579; 1 | 29 | 0 | 0 |
| 70 | 180177602; 24 | 10683591; 1 | 263 | 1 | 0 |
| 71 | 252081486; 301 | 14286053; 23 | 216 | 0 | 0 |
| 72 | 832749317; 326 | 52496425; 24 | 957 | 2 | 0 |
| 73 | 1181905728; 2953 | 71422299; 299 | 1462 | 7 | 0 |
| 74 | 1660936269; 3305 | 96274879; 324 | 1061 | 3 | 0 |
| 75 | 5454198703; 3684 | 348416132; 350 | 5155 | 14 | 0 |

Every common-mask survivor is at landing 4. The length-69 dyadic sum reproduces the earlier full-ascent count 2,772,580. The linked prime visits at the new lengths use no prime greater than 9601.

Earlier archive inputs: [valuation/conductor pairing](https://github.com/eliottcassidy2000/math/commit/34297d0703d35cc1ea018e8b386e85e219db4846) separates stable residue information from the first changing layer; the [October affine Hydra audit](https://github.com/eliottcassidy2000/math/commit/ce4217df30bcf1e84c2e1c3bfe1ccff26fec9649) warns against replacing a concrete branch by a translated clock; the [May product graph and staircase](https://github.com/eliottcassidy2000/math/commit/82b66aaf7fb142a3f5d7fb470e6a5aef545fd5e1) suggests naming the common coordinates of the product instead of projecting them away.

## Standalone replay

Save the blocks as `scan.cpp` and `veto.cjs`. Compile and run as follows. The staged file contains only shared-mask survivors, not the full list of dyadic passes.

```sh
g++ -O3 -std=c++17 scan.cpp -o scan
for l in 69 70 71 72 73 74 75; do
  ./scan "$l" "$l" > candidates.tsv
  node veto.cjs candidates.tsv
done
```

```cpp
#include <bits/stdc++.h>
using namespace std;
using I=__int128_t;using U=__uint128_t;
I P2[125],P3[78];
string st(I x){if(!x)return "0";bool neg=x<0;if(neg)x=-x;string s;while(x){s+=char('0'+x%10);x/=10;}if(neg)s+='-';reverse(s.begin(),s.end());return s;}
I mod(I a,I m){I z=a%m;return z<0?z+m:z;}
I inv(I a,I m){I b=m,x=1,y=0;for(a=mod(a,m);b;){I q=a/b,c=a%b,z=x-q*y;a=b;b=c;x=y;y=z;}if(a!=1)abort();return mod(x,m);}
bool loc(I n,int N,I H){if(!n)return true;int v=0;for(;!(n&1);v++)n>>=1;return !(v&1)&&((U(n)*U(H))&(U(P2[min(3,N-v)])-1))==1;}
int L,j,r,g,t0,bits,d;I A,D,Bmark, m0,rhs[78][78],mm[78];bool cut[78][78],below[78][78];unsigned long long nheight,ndyad,nmask;
vector<bool> smask;I inv3[78];

struct Prime{int p;vector<pair<int,uint64_t>>x;vector<bool>S;};
vector<Prime> bank;
vector<vector<uint64_t>> tabgate[78];
void make_bank(){
 const long long E[]={4920977179LL,13043710528LL,5666050279LL,12298637428LL}, ES[]={23573,64920,89109,130456};
 for(int p=5;p<=1000;p+=2){
  bool isp=true;for(int t=2;t*t<=p;++t)if(p%t==0)isp=false;
  if(!isp)continue;
  vector<bool>S(p);for(int i=0;i<p;++i)S[i*i%p]=true;
  vector<int>x;int u=1,v=1;do{x.push_back(v*v%p);int uu=(5*u+12*v)%p;v=(2*u+5*v)%p;u=uu;}while(u!=1||v!=1);
  int d=x.size(),g1=gcd<long long>(d,14755320498LL),g2=gcd(d,131072);
  map<int,uint64_t> masks;for(int i=0;i<d;++i){
   uint64_t mask=0;int id=0;
   for(int a=0;a<4;a++)for(int b=0;b<4;b++)if(E[a]%2==ES[b]%2){
    if(E[a]%g1==i%g1&&ES[b]%g2==i%g2)
     for(int t=0;t<7;++t)if(t%gcd(d,7)==i%gcd(d,7))mask|=1ull<<(7*id+t);
    ++id;
   }
   if(mask)masks[x[i]]|=mask;
  }
  vector<pair<int,uint64_t>> keep(masks.begin(),masks.end());bank.push_back({p,move(keep),move(S)});
 }
 sort(bank.begin(),bank.end(),[](auto&a,auto&b){return make_pair(a.x.size(),a.p)<make_pair(b.x.size(),b.p);});
}
bool gate(int h,I ca,I co){
 uint64_t alive=(1ull<<56)-1;
 for(size_t k=0;k<bank.size();++k){
  auto& a=bank[k];int p=a.p;auto& arr=tabgate[h][k];
  if(arr.empty()){
   arr.assign(p,false);
   int F=int(mod(P3[h],p)*D*(14755320499LL%p)%p),u=int(mod(ca,p)*(8*mod(P3[20],p))*F%p);
   int v=int(mod(ca,p)*(92064214136LL%p)*F%p),w=int(D*(14755320499LL%p)*F%p);
   for(int t=0;t<p;++t)for(auto [x,mask]:a.x)if(a.S[(u*x+v+w*t)%p])arr[t]|=mask;
  }
  alive&=arr[int(mod(co,p))];if(!alive)return false;
 }
 return true;
}

unsigned long long remain;
void dfs(int l,int h,I c,U word){
 if(cut[l][h])return;
 if(l==L){
  if(!below[l][h])return;
  nheight++;
  I H=P3[h],co=c-d*H,ca=A*(P2[l]+H);
  unsigned ix=unsigned(U(co)*U(inv3[h]))&(smask.size()-1);
  if(!smask[ix])return;
  nmask++;
  int v=0;for(I u=co;!(u&1);u/=2)++v;
  for(int k=7;k<=max(7,(v+j+5)/3);++k){
   int t=3*k-j,N=t+3;if(N>=125)abort();U mask=U(P2[N])-1; I z=I((U(ca)*U(P2[t])+U(co))&mask);
   if(loc(z,N,H)){
    ndyad++;if(!gate(h,ca,co))return;remain++;cout<<j<<" "<<l<<" "<<h<<" "<<st(c)<<" "<<st(ca)<<" "<<st(co)<<" "<<st(I(word))<<"\n";break;
   }
  }
  return;
 }
 dfs(l+1,h,2*c,word<<1);
 I c1=2*c-P3[h];
 if(h>=g+22||mod(c1,mm[h+1])==rhs[l+1][h+1])dfs(l+1,h+1,c1,(word<<1)+1);
}
int main(int argc,char**argv){
 P2[0]=P3[0]=1;for(int i=1;i<125;i++)P2[i]=2*P2[i-1];for(int i=1;i<78;i++)P3[i]=3*P3[i-1];
 make_bank();
 for(L=atoi(argv[1]);L<=atoi(argv[2]);++L)for(r=1;r<=2;++r){
  j=3+r;g=2+r;D=P2[j];A=P3[g];d=r==1?7:10;t0=21-j;bits=t0+3;
  int M=1<<bits, delta=int((A*P2[t0])%M);vector<bool>S(M);smask.assign(M,false);
  for(unsigned x=0;x<unsigned(M);++x)S[(U(x)*x)&(M-1)]=true;
  for(int x=0;x<M;++x)smask[x]=S[x]||S[(x+delta)&(M-1)];
  for(int h=0;h<=L;++h){mm[h]=P3[min(h,g+22)];inv3[h]=inv(P3[h],M);}
  I P=14755320499LL,J=P3[20],K=92064214136LL,dt=P3[g+22];Bmark=mod((32*J+K)*inv(P,dt),dt);
  for(int l=1;l<=L;l++)for(int h=0;h<l;h++){
   rhs[l][h]=mod(-mod(A*P2[l],dt)*mod(Bmark*inv(D,dt),dt),mm[h]);
   cut[l][h]=(A*P2[L]>D*P3[h+L-l]);
   below[l][h]=(A*P2[l]<D*P3[h]);
  }
  nheight=ndyad=nmask=remain=0;for(auto& x:tabgate){x.clear();x.resize(bank.size());}
  dfs(1,0,-2*d,0);
  cerr<<"L="<<L<<" j="<<j<<" height="<<nheight<<" suffix="<<nmask<<" dyad="<<ndyad<<" reduced="<<remain<<"\n";
 }
}
```

```js
const J=3n**20n,R=2944409909n,K=92064214136n,P=14755320499n,offset=P*R-K;
const mod=(x,m)=>(x%m+m)%m;
const inv=(x,m)=>{let a=mod(x,m),b=m,u=1n,v=0n;while(b){const q=a/b;[a,b,u,v]=[b,a%b,v,u-q*v];}if(a!==1n)throw Error('inverse');return mod(u,m);};
const pp=(p,e)=>p**BigInt(e),powmod=(a,b,p)=>{let z=1n;for(a=mod(a,p);b;b>>=1n,a=a*a%p)if(b&1n)z=z*a%p;return z;};
const primes=Array.from({length:30001},(_,i)=>i).filter(i=>i>2&&i%2&&Array.from({length:Math.floor(Math.sqrt(i))-2},(_,d)=>d+3).every(d=>i%d));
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

const fs=require('fs'),rl=require('readline');
const file=process.argv[2];const by={};
(async()=>{for await (const row of rl.createInterface({input:fs.createReadStream(file),crlfDelay:Infinity})){
 if(!row)continue;
 const [j,l,h,c,ca,co,w]=row.split(" "), t=[+j,+l,+h,c,BigInt(w).toString(2).padStart(+l,'0'),7,ca,co];
 const id=l+":"+j, rec=(by[id]??={dyad:0,advanced:0,veto:{},open:[]});rec.dyad++;
 let z=check(t);
 if(z==="open")z=test3(t,3000)||"open";
 if(z==="open"){rec.advanced++;z=exactVeto(t,30000);}
 if(z==="open")rec.open.push(t);
 else rec.veto[z]=(rec.veto[z]??0)+1;
}
for(const v of Object.values(by))assert(v.open.length===0);
console.log(JSON.stringify(by));})();
```
