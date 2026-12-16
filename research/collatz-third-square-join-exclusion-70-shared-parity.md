# Third fresh square join excluded through 70: the last tape fails on one shared exponent bit

For the fixed genuine length-(32,32) pair, all initial-ascent landings are excluded for a third fresh raw-square join from a smaller positive source through reverse length **70**. This extends the [69-step theorem](https://github.com/eliottcassidy2000/math/blob/fac9dd3cedb92a8b33d7832809c85f8493f7000c/research/collatz-third-fresh-square-join-exclusion-69.md). The [later-block result](https://github.com/eliottcassidy2000/math/blob/6610e56ecb71de5d9506eb987185a5796a653db5/research/collatz-third-square-join-later-blocks-excluded-through-75.md) already covers this length from the second eligible block. Here we cover the two remaining landings 4 and 5 at length 70. The original two joins remain genuine. This is not a statement about other pairs or general Collatz.

## The shared state that matters

The [Gilbreath shared-phase top cones](https://github.com/eliottcassidy2000/math/blob/3ef597c510837950f2734324bc508786f252a625/research/gilbreath-shared-mod3-mod5-top-cones-through-199999.md) and the [joint crown overlap budgets](https://github.com/eliottcassidy2000/math/blob/5cf45f72448958190de5865f20c27344c4c189b3/research/gilbreath-uniform-196-corrected-tariff-joint-shores.md) both retain a common input before joining vetoes. The [common exponent graph test](https://github.com/eliottcassidy2000/math/blob/9eea732e7156c29d07722866a385f3e02186ab9b/research/collatz-common-exponent-shared-digit-tree-and-cycle-tests.md) makes the corresponding CRT rule exact. The useful transfer in this layer is unusually small: **keep the parity bit of the Pell exponent across two primes**. No signed seam is assumed.

The census is:
| Landing | Height and ternary | Dyadic | Cheap primes | Coefficient factors and ternary squares | Separate full linked prime tests | Shared 5 and 73 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 180177602 | 10683591 | 178533 | 163566 | 1 | 0 |
| 5 | 24 | 1 | 0 | 0 | 0 | 0 |

The tape left by the separate tests is
`0011100011111110000110110110110110101111101000011111110011111111001011`.
It has h=45 odd inverses. The exact ternary exponent classes are 8496693139 and 18957046342 modulo 20920706406. After adjoining the dyadic and integrality classes, the cleared square expression modulo 5 is **3 on the odd branch and 1 on the even branch**. Modulo 73 it is **12 on the odd branch and 17 on the even branch**. The first prime rejects the odd branch, the second rejects the even: 3 is a nonsquare mod 5 and 17 is a nonsquare mod 73. Keeping the same branch leaves no seed, including those with no table seam.

## Exhaustiveness and implementation

This uses the [marked-prefix census](https://github.com/eliottcassidy2000/math/blob/b5dfbe1e93754fa23791bde9b5051b7cd79b505b/research/collatz-third-square-join-exclusion-65-marked-prefix.md) and the [slope bounds and forced-multiple-of-three pruning](https://github.com/eliottcassidy2000/abstract-structures/blob/de2548d4823c17d699ea9aab8981218f5e6018d3/concepts/guarded-computation/collatz-third-fresh-square-join-67-prime-13121.md). At known ternary residue 2, an even step followed by another even step is forced if two slots remain; collapsing this pair does not remove any legal tape. At depth h≥g+22 no extra ternary digit is assumed, so both inverse branches are retained even if one might be illegal for an actual seed. The C++ state keeps the integer intercept and its residue; the 2-adic test either covers successive exact rung residues or uses the stabilized odd unit. Its first prime bank is generated from the original projective square expression and gives only necessary checks. The linked checker then solves the exact ternary phase and combines it, the fixed integrality class, and the dyadic class before reducing modulo each prime period. The square read is invariant under multiplying the Pell state by −1, so terminating the clock at either sign is valid. For the last tape the **same merged class** is required to pass both 5 and 73.

## Replay

Save the following as early.cpp and gate.js respectively, then run:

```sh
g++ -O3 -std=c++17 early.cpp -o early
node gate.js --bank >/tmp/coll_early_bank.txt
./early 4 70 > /tmp/four70
./early 5 70 > /tmp/five70
node gate.js /tmp/four70 /tmp/five70
```

```cpp
#include <bits/stdc++.h>
using namespace std; using I=__int128_t; using U=__uint128_t; using L=long long; using Z=I;
struct Prime{int p; vector<int> v,s;}; vector<Prime> bank;
struct Pres{int p,aff,cons,sl; const Prime* set;};
struct State{L target,mod; I ca,th; int follow,terminal; vector<Pres> v;};
State tab[82][82]; I HH[82],AA[82]; L pp3[27],M; int j,G,d,ell; unsigned long long visits=0,tapes=0,dyad=0,open=0;
I ph(int k){return I(1)<<k;}
int mp(I a,int p){int t=a%p;return t<0?t+p:t;}
int v2(U x){uint64_t a=x;return a?__builtin_ctzll(a):64+__builtin_ctzll(uint64_t(x>>64));}
string dec(I a){if(a==0)return "0";bool n=a<0;if(n)a=-a;string o;while(a){o+=char('0'+a%10);a/=10;}if(n)o+='-';reverse(o.begin(),o.end());return o;}
bool is2(I ca,I co,I H){
 int v=v2(U(co)), step=21-j;
 for(int t=step;;t+=3){
  int N=t+3;
  if(t>v+2){return !(v&1)&&((U(co)>>v)*U(H)&7)==1;}
  if(N>=128)return true; U n=(U(ca)<<t)+U(co);n&=(U(1)<<N)-1;
  if(!n)return true;
  int w=v2(n),s=min(3,N-w);
  if(!(w&1)&&(((n>>w)*U(H))&((1<<s)-1))==1)return true;
 }
}
void candidate(int h,I c,U word){
 auto &a=tab[ell][h]; if(a.terminal>0||(!a.terminal&&c>=-5*HH[h]))return;
 tapes++; I co=c-d*HH[h];if(!is2(a.ca,co,HH[h]))return;dyad++;
 for(const auto& e:a.v){
   int b=e.cons+e.sl*mp(co,e.p); b%=e.p;
   bool ok=false;for(int x:e.set->v)if(e.set->s[(e.aff*x+b)%e.p]){ok=true;break;}
   if(!ok)return;
 }
 open++; string w;for(int k=ell-1;k>=0;k--)w+=char('0'+((word>>k)&1));
 cout<<j<<" "<<ell<<" "<<h<<" "<<dec(c)<<" "<<w<<" 7 "<<dec(a.ca)<<" "<<dec(co)<<"\n";
}
void dfs(int l,int h,I c,L r,U word){
 auto &a=tab[l][h];
 if(l==ell){candidate(h,c,word);return;}
 if(a.follow>0||(!a.follow&&c>=a.th))return;
 bool odd=true; int digit=3;
 if(h<G){L z=r-a.target;if(z<0)z+=M;assert(z%a.mod==0);digit=(z/a.mod)%3;
  if(digit==0&&a.terminal>=0)return;odd=digit==2;
 }
 const L r0=r*2>=M?r*2-M:r*2;
 if(digit==2&&l+2<=ell){const L rr=r0*2>=M?r0*2-M:r0*2;dfs(l+2,h,c*4,rr,word<<2);}
 else dfs(l+1,h,c*2,r0,word<<1);
 if(odd){L r1=r0-a.mod;if(r1<0)r1+=M;dfs(l+1,h+1,c*2-HH[h],r1,(word<<1)|1);}
}
int main(int argc,char**argv){
 if(argc!=3)return 1;j=atoi(argv[1]);ell=atoi(argv[2]);assert(j>=4&&j<=5&&ell<=77);
 ifstream f("/tmp/coll_early_bank.txt"); int p,n;
 while(f>>p>>n){Prime x;x.p=p;x.s.assign(p,0);for(int k=0;k<p;k++)x.s[k*k%p]=1;for(int k=0;k<n;k++){int a;f>>a;x.v.push_back(a);}bank.push_back(move(x));}
 assert(bank.size()==428);
 G=22+j-1;d=j==4?7:10;pp3[0]=1;for(int i=1;i<=G;i++)pp3[i]=pp3[i-1]*3;M=pp3[G];
 HH[0]=AA[0]=1;for(int i=1;i<=ell;i++)HH[i]=3*HH[i-1];I A=HH[j-1],D=ph(j);
 for(int l=1;l<=ell;l++)for(int h=0;h<l;h++){
  State &s=tab[l][h];s.mod=pp3[min(h,G)];s.ca=A*(ph(l)+HH[h]);I a=A*ph(l),H=HH[h];
  s.terminal=(a>D*H)-(a<D*H);
  s.target=mp(0,7); I y=(30838685117LL*(a%M))%M;
  for(int k=0;k<j;k++)y=(y%2?y+M:y)/2;
  s.target=y?M-y:0;
  Z hn=1;for(int k=l;k<ell;k++)hn*=3;
  Z lhs=Z(A)*ph(ell),rhs=Z(D)*H*hn;
  s.follow=(lhs>rhs)-(lhs<rhs);
  if(s.follow==0){
   Z z=-4*Z(H)*hn; Z t=Z(1)<<(ell-l);
   s.th=(z/t)-H; // truncation toward zero is ceil for a negative quotient.
  }
  if(l!=ell||s.terminal>0)continue;
  for(const auto& e:bank){int p=e.p; L F=mp(D,p)*L(mp(H,p))*mp(14755320499LL,p)%p,ca=mp(s.ca,p);
   int aff=8L*mp(HH[20],p)*ca*F%p,cons=ca*L(mp(92064214136LL,p))*F%p,sl=mp(D,p)*L(mp(14755320499LL,p))*F%p;
   s.v.push_back({p,aff,cons,sl,&e});}
 }
 dfs(1,0,-2*d,M-2*d,0);
 cerr<<"census "<<j<<" "<<ell<<" "<<tapes<<" "<<dyad<<" "<<open<<"\n";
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


function crtPair(A,B){let [a,m]=A,[b,n]=B,g=v_gcd(m,n);if((b-a)%g)return null;let q=n/g;if(q===1n)return A;return [v_mod(a+m*v_mod((b-a)/g*v_inv(m/g,q),q),m*q),m*q];}
function getJoint(ph){const set=new Map;
 for(const t of ph)for(const e of v_E){const a=crtPair(t,[e,v_P-1n]);if(!a)continue;
  for(const b of v_ES){let z=crtPair(a,[b,131072n]);if(z)set.set(z.join(),z);}}
 return [...set.values()];
}
const bs=[];
for(const p of primes.concat(13121)){if(p===3)continue;let v=1,u=1,n=0,sq=new Uint8Array(p),V=[];
 for(let k=0;k<p;k++)sq[k*k%p]=1;
 do{V.push(v*v%p);[u,v]=[(5*u+12*v)%p,(2*u+5*v)%p];n++;}while(!((u===1&&v===1)||(u===p-1&&v===p-1)));
 bs.push([p,BigInt(p),n,BigInt(n),V,sq,new Map]);
}
const ssCache=new Map;
function fastVeto(t){
 const [F,A,B,ph]=v_classes(t),classes=getJoint(ph);if(!classes.length)return "phase";
 const desc=classes.map(x=>x[1]).join(),gdkey=desc;
 let P=ssCache.get(gdkey);
 if(!P){
  P=bs.map(x=>[x,classes.map(y=>Number(v_gcd(x[3],y[1])))]);
  P.sort((a,b)=>a[0][2]*a[1].reduce((t,g)=>t+1/g,0)-b[0][2]*b[1].reduce((t,g)=>t+1/g,0));
  ssCache.set(gdkey,P);
 }
 const AF=F*A,BF=F*B;
 for(const [s,gs] of P){
   const [p,Z,d,_,V,sq,cache]=s;let aa=Number(v_mod(AF,Z)),bb=Number(v_mod(BF,Z));
   if(!aa){if(!sq[bb])return p;continue;}
   let ok=false;
   for(let k=0;k<gs.length&&!ok;k++){
    const m=gs[k],r=Number(classes[k][0]%BigInt(m)),key=m*p+r;let v=cache.get(key);
    if(!v){let set=new Set;for(let j=r;j<d;j+=m)set.add(V[j]);v=Array.from(set);cache.set(key,v);}
    ok=v.some(z=>sq[(aa*z+bb)%p]);
   }
   if(!ok)return p;
 }
 return "open";
}

if(process.argv[2]==="--bank"){console.log(bank.map(([_,p,q,x])=>[p,x.length,...x].join(" ")).join("\n"));process.exit(0);}
const fs=require("fs");
primes.push(13121);
for(const fn of process.argv.slice(2)){
 const a=fs.readFileSync(fn,"utf8").trim().split("\n").filter(Boolean);
 let checked=0, full=0, open=0;const v={};let unresolved=[];
 for(const s of a){
  const t=s.split(" ");for(const j of [0,1,2,5])t[j]=Number(t[j]);
  let z=check(t);if(z==="open")checked++;
  if(z==="open"){full++;z=fastVeto(t);v[z]=(v[z]||0)+1;}
  if(z==="open"){open++;unresolved.push(t);console.log("OPEN",s)}
 }
 console.log(JSON.stringify({fn,n:a.length,checked,full,open,v})); for(const t of unresolved){const [F,A,B,ph]=v_classes(t);const joint=getJoint(ph);assert(joint.length===8);assert(joint.every(([r,m])=>[5,73].some(q=>{const [,P,d,D,V,sq]=bs.find(x=>x[0]===q),g=Number(v_gcd(m,D));return !V.some((z,i)=>i%g===Number(r%BigInt(g))&&sq[Number(v_mod((A*BigInt(z)+B)*F,P))]);})));}
}

```
