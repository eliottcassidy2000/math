# Third fixed-pair square join excluded through 75 inverses

For the genuine fixed [(32,32) pair](https://github.com/eliottcassidy2000/math/blob/f671ad9c63b6ff282cf53762a8ed17bcca8d123e/research/collatz-sharp-paired-square-join-horizon-32.md), every rung k≥7 has **no third fresh raw-square join at reverse length ≤75** on the initial repeated 110 ascent. No table-seam condition is imposed. The [previous all-ascent cutoff was 71](https://github.com/eliottcassidy2000/math/blob/946282321d399e0c2753d7e7677f83cfbb249bd9/research/collatz-third-square-join-exclusion-71-two-parity-fibers.md). For 72…75, the [later-block exclusion](https://github.com/eliottcassidy2000/math/blob/6610e56ecb71de5d9506eb987185a5796a653db5/research/collatz-third-square-join-later-blocks-excluded-through-75.md) handles every landing except 4 and 5; [Fermat independently handles landing 5](https://github.com/eliottcassidy2000/math/blob/07c9ac9f81b5b542b9e728e24c6289fb12d9e1ed/research/fermat-collatz-first-block-landing-five-through-75-and-7-31-landing-four.md). The new part closes landing 4 throughout 72…75. This is a bounded exclusion for a fixed pair, not general Collatz descent.

## Tests and transfer

1. Use the marked ternary prefix congruence from the [65-step engine](https://github.com/eliottcassidy2000/math/blob/b5dfbe1e93754fa23791bde9b5051b7cd79b505b/research/collatz-third-square-join-exclusion-65-marked-prefix.md), writing the reverse vertex as (A·2^l B/2^j−C)/3^h with C>0. Its two updates on C are doubling and doubling plus 3^h. The fixed congruence on B pins the first g+22 digits in this numerator, where A=3^g. The stated ternary test is automatic after that precision is saturated.
2. Before branching, use the [same-suffix dyadic height table](https://github.com/eliottcassidy2000/math/blob/01ffdc650fbbfcd3b34831599aa5a52599ac5d4b/research/collatz-gilbreath-shared-boundary-exact-suffix-and-extreme-transfers.md). The suffix that makes the height as small as possible must also pass the terminal test modulo 512, on the same current residue. In this calculation an overall slope is never exactly one: 3^g·2^L=2^j·3^h would force L=j. A larger slope cannot be repaired by the offset, since the pair has B>2^(10^14); even the unscaled offset bound (d+1)3^75 is far smaller. Run the full old dyadic test on the remaining leaves for every pre-stabilization rung and the stable tail. The unsigned 128-bit guard at a too-wide test retains the tape rather than rejecting it. The generator also applies the inexpensive separate-prime bank through 3000, using the compatible projections of the P−1 and dyadic classes.
3. Refine this with the same ternary phase through modulus 3^5, using the [published 61-step small ternary test](https://github.com/eliottcassidy2000/abstract-structures/blob/78783b0492138447b9696b81106d292f45a2fc85/concepts/guarded-computation/collatz-third-square-join-61-common-pell-phases.md). Then insert the full ternary phase and combine it by CRT with the original integrality and dyadic restrictions. Keep an anchor class only if it can pass *every* prime through 3000. For prime pairs ≤251 also require both to agree with the same anchor and with each other on the gcd of their periods. All these are necessary checks on a single exponent; no independence or seam hypothesis is used.
4. Four exact words remain after that bank. Raise the separate-prime ceiling on these four to 10,002, keeping the same full anchor classes. The last ledger is length 73: 3389; length 75: 3389, 3457, and 3583. The two-prime and finite-anchor method is the transfer from the shared-input cone and crown overlap tests; the explicit exponent is never changed independently between checks.

The necessary-screen ledger for the new landing is:

| Length at landing 4 | Full dyadic passes | Cheap prime bank | With small ternary phase | After shared anchor/pair | After last veto |
|---:|---:|---:|---:|---:|---:|
|72|52496425|589265|2549|0|0|
|73|71422299|968173|4228|1|0|
|74|96274879|788718|3204|0|0|
|75|348416132|2830656|16931|3|0|

## Standalone replay

Save the three code blocks as `early_native.cc`, `early_mod_frag.cc`, and `early_stage2.cjs`. Compile both C++17 files with optimization. The generator uses unsigned 128-bit arithmetic available in GCC, and writes a sizable intermediate tape file. The Node program's stderr is the ledger; stdout contains only the unresolved tapes. Commands for the new length range:

```sh
g++ -O3 -std=c++17 early_native.cc -o early_native
g++ -O3 -std=c++17 early_mod_frag.cc -o early_mod_frag
./early_native 72 75 > early_native_hits.txt
./early_mod_frag early_native_hits.txt > early_mod_hits.txt
node early_stage2.cjs early_mod_hits.txt > early_linked_open.txt
sed -e 's/p>3000/p>10002/g;s/p<=251/p<=10002/g;s/strong(t,3000)/strong(t,10002)/g' early_stage2.cjs > early_open_deep.cjs
sed -E 's/^open (\[[^]]*\]).*$/\1/' early_linked_open.txt | python3 -c 'import json,sys; [print(*json.loads(l)) for l in sys.stdin]' > early_deep_input.txt
node early_open_deep.cjs early_deep_input.txt
```

The final stdout is empty. For comparison the full run began at 69. The four rows to enter the final gate are:
```text
4 73 47 -874591632609865371717552 0011101011111110001011011011011000100111110111111010110111111110011110000 7 972905777766813430309833 -1060713333122567894732061
4 75 48 -836082671196050158384917 001110001111111000011011011011011010111101110110010111011110110011110101011 7 3173725123375401132469083 -1394447772734157727428444
4 75 48 -748469210866707306458421 001110101111110011000100010110100011111011110100111111010110111111111001011 7 3173725123375401132469083 -1306834312404814875501948
4 75 50 -5083978386957580988449245 001110101111111000101101101101100011011101101110111101111111011011011001011 7 20403276827979863262955059 -10109264300800549109840988
```

### C++ generator
```cpp
#include <bits/stdc++.h>
using namespace std;using U=__uint128_t;using LL=long long;using i128=__int128_t;
U p2[128],p3[110];LL J, P=14755320499LL,K=92064214136LL;
int L,r,j,g,d,top,M=512,I3=171; LL TP,good[100][32],p3l[32]; signed char H[100][512]; U Z[100][512]; int slope[110]; char word[101]; uint64_t calls=0,go=0,raw=0,masked=0;
struct Bk{int p;vector<int> sq,xs;}; vector<Bk> bank;
vector<vector<vector<unsigned char>>> masks;
LL mod(i128 x,LL m){x%=m;return x<0?x+m:x;}
LL inv(LL x,LL m){LL a=x,b=m,u=1,v=0;while(b){LL q=a/b,t=a%b;a=b;b=t;t=u-q*v;u=v;v=t;} assert(a==1);return mod(u,m);}
string us(U a){if(!a)return "0";string z;while(a){z+=char('0'+a%10);a/=10;}reverse(z.begin(),z.end());return z;}
int sh(int u,bool o){return (o?((2*u-1)*I3):2*u)&(M-1);}
void mkbank(){
 LL E[]={4920977179LL,13043710528LL,5666050279LL,12298637428LL};int S[]={23573,64920,89109,130456};
 for(int p=5;p<=3000;p+=2){
 bool ok=true;for(int x=3;x*x<=p;x+=2)if(p%x==0)ok=false;if(!ok)continue;
 vector<int> sq(p);for(int x=0;x<p;x++)sq[x*x%p]=1;
 vector<int> vs;int u=1,v=1;do{vs.push_back(v*v%p);int z=(5*u+12*v)%p;v=(2*u+5*v)%p;u=z;}while(u!=1||v!=1);
 int a=gcd((LL)vs.size(),P-1),b=gcd((int)vs.size(),131072); vector<int> xs;
 for(int i=0;i<(int)vs.size();i++){bool x=false,y=false;for(auto e:E)x|=e%a==i%a;for(auto e:S)y|=e%b==i%b;if(x&&y)xs.push_back(vs[i]);}
 sort(xs.begin(),xs.end());xs.erase(unique(xs.begin(),xs.end()),xs.end());bank.push_back({p,sq,xs});
 }
 stable_sort(bank.begin(),bank.end(),[](auto&a,auto&b){return a.xs.size()<b.xs.size();});
}
bool loc(U ca,U co,U de,int j){
 int v=0;U z=co;while(!(z&1)){v++;z>>=1;}
 for(int k=7;k<=max(7,(v+j+5)/3);k++){
  int t=3*k-j,N=t+3;U T;
  if(N<128)T=((ca<<t)-co)&((U(1)<<N)-1);
  else return true; // conservative overflow guard
  if(!T)return true;int w=0;while(!(T&1)){T>>=1;w++;}
  if(!(w&1)&&((T*(de&7))&((1<<min(3,N-w))-1))==1)return true;
 }
 return false;
}
void dfs(int l,int h,U C,int u,LL rho){
 calls++;int n=L-l,b=H[n][u];if(b<0||slope[h+b]>0)return;
 if(slope[h+b]==0&& (C<<n)+Z[n][u]*p3[h]<=5*p3[h+b])return;
 if(!n){
  raw++;
  U ca=p3[g]*(p2[L]+p3[h]),co=C+d*p3[h];
  if(!loc(ca,co,p3[h],j))return;
  go++;
  for(int k=0;k<(int)bank.size();k++)if(!masks[h][k][co%bank[k].p])return;
  masked++;word[L]=0;cout<<j<<" "<<L<<" "<<h<<" -"<<us(C)<<" "<<word<<" 7 "<<us(ca)<<" -"<<us(co)<<"\n";return;
 }
 word[l]='0'; if(h>=top)dfs(l+1,h,C*2,sh(u,0),0);
 else dfs(l+1,h,C*2,sh(u,0),(2*rho)%TP);
 word[l]='1'; if(h>=top)dfs(l+1,h+1,C*2+p3[h],sh(u,1),0);
 else {LL z=(2*rho+p3l[h])%TP;if(z%p3l[h+1]==good[l+1][h+1])dfs(l+1,h+1,C*2+p3[h],sh(u,1),z);}
}
int main(int argc,char**argv){
 for(int x=0;x<127;x++)p2[x]=U(1)<<x;p3[0]=1;for(int x=1;x<81;x++)p3[x]=p3[x-1]*3;J=p3[20];mkbank();
 for(L=atoi(argv[1]);L<=atoi(argv[2]);L++)for(r=1;r<=2;r++){
 j=3+r;g=2+r;d=r==1?7:10;top=g+22;TP=p3[top];
 LL B=mod((32*(i128)J+K)*inv(P,TP),TP),id=inv(1LL<<j,TP);
 for(int i=0;i<=top;i++)p3l[i]=p3[i];
 for(int l=0;l<=L;l++)for(int h=0;h<=top;h++)good[l][h]=mod((i128)(p3[g]%p3[h])*LL(p2[l]%p3[h])* (B%p3l[h]) %p3l[h] * (id%p3l[h]),p3l[h]);
 vector<bool> sq(M);for(int x=0;x<M;x++)sq[x*x&(M-1)]=1;
 for(int u=0;u<M;u++){H[0][u]=sq[(u-d)&(M-1)]?0:-1;Z[0][u]=0;}
 for(int n=1;n<=L;n++)for(int u=0;u<M;u++){
 int x=sh(u,0),y=sh(u,1),a=H[n-1][x],b=H[n-1][y]<0?-1:H[n-1][y]+1;
 if(a<0&&b<0){H[n][u]=-1;Z[n][u]=0;continue;}
 U ka=Z[n-1][x],kb=p2[n-1]+3*Z[n-1][y];if(a>b||(a==b&&ka>=kb)){H[n][u]=a;Z[n][u]=ka;}else{H[n][u]=b;Z[n][u]=kb;}
 }
 for(int h=0;h<=L;h++){U x=p3[g]*p2[L],y=p2[j]*p3[h];slope[h]=(x>y)-(x<y);}
 masks.assign(L+1,{});
 for(int h=0;h<=L;h++){
  U ca=p3[g]*(p2[L]+p3[h]);
  for(auto bk:bank){int p=bk.p; vector<unsigned char> m(p);LL F=((LL)(p3[h]%p)*(1LL<<j)%p)*(P%p)%p,Uu=mod(8*(i128)(J%p)*(ca%p),p);
  for(int co=0;co<p;co++){LL V=mod((i128)(ca%p)*(K%p)-(i128)(1LL<<j)*co*(P%p),p); 
   if(!Uu)m[co]=bk.sq[mod(V*F,p)]; else for(int x:bk.xs)if(bk.sq[mod((Uu*x+V)*F,p)]){m[co]=1;break;}}
  masks[h].push_back(move(m));}
 }
 calls=go=raw=masked=0;word[0]='0';dfs(1,0,2*d,(-2*d)&(M-1),2*d);
 cerr<<L<<" "<<j<<" "<<calls<<" "<<raw<<" "<<go<<" "<<masked<<endl;
 }
}
```

### C++ small ternary bank
```cpp
#define main first_main
#include "early_native.cc"
#undef main
U R=2944409909ULL;
struct B2{int p,d,g1,g2,g3,g12,g13,g23;vector<int> val,sq;unordered_map<int,vector<int>> cache;};
vector<B2> bank2; vector<int> phase[243];int d3; LL E2[]={4920977179LL,13043710528LL,5666050279LL,12298637428LL};int S2[]={23573,64920,89109,130456};
vector<int> orbit(int p){int u=1,v=1;vector<int> a;do{a.push_back(v*v%p);int z=(5*u+12*v)%p;v=(2*u+5*v)%p;u=z;}while(u!=1||v!=1);return a;}
void banks(){
 auto A=orbit(243);d3=A.size();for(int i=0;i<d3;i++)phase[A[i]].push_back(i);
 for(int p=5;p<=3000;p+=2){
 if(!all_of(bank.begin(),bank.end(),[&](auto& b){return b.p!=p;})){
  auto val=orbit(p);int d=val.size();vector<int> sq(p);for(int i=0;i<p;i++)sq[i*i%p]=1;
  bank2.push_back({p,d,(int)gcd((LL)d,P-1),gcd(d,131072),gcd(d,d3),(int)gcd(P-1,131072LL),(int)gcd(P-1,(LL)d3),gcd(131072,d3),val,sq,{}});
 }}
}
vector<int>& xs(B2& b,int x){
 auto it=b.cache.find(x);if(it!=b.cache.end())return it->second;
 vector<int>A;
 for(int e=0;e<b.d;e++){
 bool yes=false;
 for(auto u:E2)if(u%b.g1==e%b.g1)
  for(int v:S2)if(v%b.g2==e%b.g2&&u%b.g12==v%b.g12)
    for(int w:phase[x])if(w%b.g3==e%b.g3&&u%b.g13==w%b.g13&&v%b.g23==w%b.g23)yes=true;
 if(yes)A.push_back(b.val[e]);
 }
 sort(A.begin(),A.end());A.erase(unique(A.begin(),A.end()),A.end());
 return b.cache.emplace(x,move(A)).first->second;
}
U uu(string s){U a=0;for(char c:s)if(isdigit(c))a=a*10+c-'0';return a;}
struct Params{LL den,m,ip;vector<array<LL,4>> cs;};map<tuple<int,int,int>,Params> ps;
int main(int argc,char**argv){
 p3[0]=1;for(int x=1;x<81;x++)p3[x]=p3[x-1]*3;J=p3[20];mkbank();banks();
 LL shift=((i128)P*R-K)/J,i8=inv(8,243);map<pair<int,int>,array<int,2>> counts;
 for(int i=1;i<argc;i++){ifstream f(argv[i]);string line;while(getline(f,line)){
  istringstream st(line);int j,l,h,k;string c,w,cas,cos; if(!(st>>j>>l>>h>>c>>w>>k>>cas>>cos))continue;
  auto & ct=counts[{l,j}];ct[0]++;
  int g=2+j%3; U ca=uu(cas),co=uu(cos);
  auto key=make_tuple(j,l,h);auto it=ps.find(key);if(it==ps.end()){
   LL den=p3[g+20],m=243*den,ip=inv((ca/p3[g])%243,243);
   vector<array<LL,4>> C;
   for(auto& b:bank2){LL p=b.p,F=mod((i128)(1LL<<j)*(p3[h]%p)*(P%p),p);
   C.push_back({F,mod((i128)8*(J%p)*(ca%p),p),mod((i128)(ca%p)*(K%p),p),mod((i128)(1LL<<j)*(P%p),p)});}
   it=ps.emplace(key,Params{den,m,ip,move(C)}).first;
  }
  auto & Q=it->second;
  LL z=mod((i128)(1LL<<j)*(co%Q.m)-(i128)(ca%Q.m)*(R%Q.m),Q.m);
  assert(z%Q.den==0);
  int x=mod((shift+mod((i128)z/Q.den*Q.ip,243)*(i128)P)*i8,243);
  bool pass=true;
  for(int i=0;i<(int)bank2.size()&&pass;i++){
    auto& b=bank2[i];auto [F,Uu,V,CD]=Q.cs[i];LL w0=mod(V-(i128)CD*(co%b.p),b.p);
    auto & allowed=xs(b,x);
    bool ok=false;for(int a:allowed)if(b.sq[mod((Uu*a+w0)*F,b.p)]){ok=true;break;}if(!ok)pass=false;
  }
  if(pass){ct[1]++;cout<<line<<endl;}
 } }
 for(auto [x,r]:counts)cerr<<x.first<<" "<<x.second<<" "<<r[0]<<" "<<r[1]<<endl;
}
```

### Node full-phase gate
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

const fs=require('fs'), readline=require('readline');
const crt=(r,m,s,n)=>{const g=gd(m,n);if((s-r)%g)return null;let z=n/g;return [z===1n?r:mod(r+m*mod((s-r)/g*inv(m/g,z),z),m*z),m*z];};
const small=[];
for(const p of primes){if(p===3||p>3000)continue;const sq=Array(p).fill(0);for(let x=0;x<p;x++)sq[x*x%p]=1;let rows=[],u=1,v=1;
 do{rows.push(v*v%p);const z=(5*u+12*v)%p;v=(2*u+5*v)%p;u=z;}while(u!==1||v!==1);
 small.push([p,BigInt(p),rows,sq,BigInt(rows.length)]);}
const gcdTable=new Map;
function strong(t,ceil){
  const [F,A,B,phase]=v_classes(t);if(!phase.length)return ["phase"];
  const joint=[];
  for(const [s,n] of phase)for(const r of E)for(const a of ES){let Q=crt(r,n0,BigInt(a),131072n);if(Q){let J=crt(...Q,s,n);if(J)joint.push(J);}}
  if(!joint.length)return ["phase"];
  let active=joint,keep=[];
  for(const [p,Pp,rows,sq,d] of small){
    if(p>ceil)break;
    const ck0=Number(mod(B*F,Pp)),ck1=Number(mod(A*F,Pp));let allowed=(x)=>sq[(ck1*x+ck0)%p];
    if(!ck1){if(!allowed(rows[0]))return [p];continue;}
    const cache=new Map;
    const pass=(v,gb)=>{const k0=v+":"+gb;if(cache.has(k0))return cache.get(k0);let k=v;for(;k<rows.length&&!allowed(rows[k]);k+=gb);const yes=k<rows.length;cache.set(k0,yes);return yes;};
    active=active.filter(([r,N])=>{const key=d+":"+N;let gb=gcdTable.get(key);if(gb===undefined){gb=Number(gd(N,d));gcdTable.set(key,gb);}return pass(Number(r%BigInt(gb)),gb);});
    if(!active.length)return [p];
    if(p<=251)keep.push([p,d,rows.map((v,i)=>allowed(v)?i:-1).filter(i=>i>=0)]);
  }
  for(let i=0;i<keep.length;i++)for(let j=i+1;j<keep.length;j++){
    const [p,d,R]=keep[i],[p1,d1,S]=keep[j],g=Number(gd(d,d1));if(g===1)continue;
    const yes=active.some(([a,n])=>{const g1=Number(gd(n,d)),g2=Number(gd(n,d1));
      const v=Number(a%BigInt(g1)),w=Number(a%BigInt(g2)),X=new Set(R.filter(z=>z%g1===v).map(z=>z%g));
      return S.some(z=>z%g2===w&&X.has(z%g));
    });if(!yes)return [p,p1];
  }
  return ["open",active.length];
}
(async()=>{
const io=readline.createInterface({input:fs.createReadStream(process.argv[2])});let state={},ln=0;for await(const line of io){
 let t=line.trim().split(/\s+/).map((v,i)=>i<3||i===5?Number(v):v);if(t.length!==8)continue;
 let k=t[1]+":"+t[0],R=state[k]??={n:0,f:0,open:0,list:{}};R.n++;
 let z=check(t);
 if(z==="open"){R.f++;const s=strong(t,3000);z=s.join(",");if(s[0]==="open"){R.open++;console.log("open",JSON.stringify(t),s);}}
 R.list[z]=(R.list[z]??0)+1;
 if(++ln%100000===0)console.error(ln,Object.fromEntries(Object.entries(state).map(([k,v])=>[k,[v.n,v.f,v.open]])));
}
console.error(JSON.stringify(state));})().catch(e=>{console.error(e);process.exitCode=1});
```
