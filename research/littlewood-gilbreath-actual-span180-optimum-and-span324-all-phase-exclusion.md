# Actual consecutive primes attain the five-bit minimum span 180

**26,159,526,092,417 is the earliest start attaining span 180.** The consecutive prime offsets are exactly

    0, 2, 12, 20, 86, 90, 92, 102, 174, 176, 180.

The two windows share the prime at offset 90. Their half-gap words (1,5,4,33,2) and (1,5,36,1,2) agree modulo 32 and in their whole valuation triangles. Their left columns are (1,4,3,25,1) and (1,4,27,23,7); the first drops are at depths 2 and 3 to positive values. The other window order also occurs, at **57,115,050,239,237**, with offsets (0,2,12,84,86,90,92,102,110,176,180).

The [admissible minimum and complete list](https://github.com/eliottcassidy2000/math/blob/3c6d7f8330dd22ab77e2d6b66594184073de29da/research/gilbreath-all-separations-minimizer-count-and-bridge-subdivision.md) gives exactly those two 180 tapes at five bits and four 324 tapes at six bits. At starts greater than 13, an actual span-minimizing set of marks cannot saturate any small prime (the actual start proves that); primes beyond 13 have more classes than the at-most-twelve marks in these minimizers. If a *shorter* actual pair existed, discard its bridge primes before applying the admissible lower bound, so at most twelve marks suffice for the same argument. The possible small starts 3, 5, 7, 11, and 13 have no qualifying first window; see the [independent small-start replay](https://github.com/eliottcassidy2000/math/blob/15c4218032f321b151275cad5f56ed1b783d4004/research/gilbreath-actual-consecutive-span-106-optimum.md). Thus span 180 is the global actual minimum at five bits, while the exhaustive search identifies its earliest height.

## All-phase result at six bits

**No span-324 tape occurred through endpoint 10^14.** A closest near miss starts at 40,205,368,512,607: its marked primes are all present, but +6 and +100 are also prime. Both interrupt the first window; this is not a witness that can be repaired by deleting harmless bridge sites. The census covers every relevant CRT phase and certifies primes and off-tape composites, not just preblocked phases. At the earliest span-180 hit, for example, the unlisted +50 is 2,378,273 × 10,999,379, both prime.

| Tape index below | Span | All marked prime through 10^13 | Additional all-marked hits through 10^14 | Consecutive hits through 10^14 |
|---:|---:|---:|---:|---:|
| 0 | 180 | 25 | 72 | 1 |
| 1 | 180 | 35 | 100 | 1 |
| 2 | 324 | 22 | 70 | 0 |
| 3 | 324 | 20 | 84 | 0 |
| 4 | 324 | 9 | 31 | 0 |
| 5 | 324 | 26 | 102 | 0 |

Combined with the [earliest span-106 and span-132 records](https://github.com/eliottcassidy2000/math/blob/5c16ee3cb2d4dcf2aefb74f3ba366fd39af1eae7/research/littlewood-gilbreath-actual-span132-optimum-and-earliest-span106.md) and the [span-116 record](https://github.com/eliottcassidy2000/math/blob/49e94addc60ff6816c67b423c751a342510b91fc/research/littlewood-gilbreath-actual-span116-optimum-and-first-start.md), the actual minima at bits 1–5 are **106, 106, 116, 132, 180**. These are interior first-drop minima, not the leading-prime conjecture.

## Independent literal replay

```js
const V=[[0,2,12,84,86,90,92,102,110,176,180],[0,2,12,20,86,90,92,102,174,176,180],[0,2,8,140,150,162,164,170,174,312,324],[0,2,8,12,150,162,164,170,302,312,324],[0,2,14,146,152,162,164,176,180,314,324],[0,4,12,22,160,162,166,174,312,322,324]];
const a=[[26159526092417,1,[]],[57115050239237,0,[]],[40205368512607,5,[6,100]]];
function prime(x){if(x%2===0)return x===2;for(let p=3;p*p<=x;p+=2)if(x%p===0)return false;return true;}
function tri(w){const l=[],t=[];while(w.length){l.push(w[0]);t.push(...w.map(z=>z?Math.log2(z&-z):99));w=w.slice(1).map((z,i)=>Math.abs(z-w[i]));}return [l,t,l.findIndex((z,i)=>i&&z<l[i-1])];}
for(const [n,k,E]of a){
 const v=V[k],P=[];for(let h=0;h<=v.at(-1);h+=2)if(prime(n+h))P.push(h);
 if(P.join()!==[...v,...E].sort((a,b)=>a-b).join())throw Error("integer interval");
 if(!E.length){const g=u=>u.slice(1).map((x,i)=>(x-u[i])/2),A=g(v.slice(0,6)),B=g(v.slice(-6));
 const [x,y]=[A,B].map(tri);if(A.some((z,i)=>(z-B[i])%32)||x[1].join()!==y[1].join()||x[2]===y[2]||[x,y].some(z=>z[2]<2||!z[0][z[2]]))throw Error("marked pair");}
}
const f=26159526092417+50;if(f!==2378273*10999379||!prime(2378273)||!prime(10999379))throw Error("guard factorization");

```

## Full C++17 census

Use `g++ -O3 -std=c++17`. To reproduce the two columns run `./scan 10000000000000 0` and `./scan 100000000000000 10000000000000`; an optional third argument selects one tape. This is the segmented phase sieve of the span-116 check with the six new supports. Base-two filtering is used only for rejection; trial division certifies everything that remains.

```cpp
#include <bits/stdc++.h>
using namespace std;
using I=long long;
using W=unsigned __int128;
const vector<vector<int>> tapes={{0,2,12,84,86,90,92,102,110,176,180},{0,2,12,20,86,90,92,102,174,176,180},{0,2,8,140,150,162,164,170,174,312,324},{0,2,8,12,150,162,164,170,302,312,324},{0,2,14,146,152,162,164,176,180,314,324},{0,4,12,22,160,162,166,174,312,322,324}};
const int M=510510,B=32768,K=19*23*29;
I expmod(I a,I d,I n){I x=1;for(;d;d>>=1,a=(W)a*a%n)if(d&1)x=(W)x*a%n;return x;}
bool filter(I n){if(n%2==0)return n==2;I d=n-1;int s=0;while(!(d&1)){s++;d>>=1;}
 I x=expmod(2,d,n);if(x==1||x==n-1)return true;while(--s>0){x=(W)x*x%n;if(x==n-1)return true;}return false;}
int main(int argc,char**argv){
 I X=argc>1?stoll(argv[1]):10000000000000LL;
 I Y=argc>2?stoll(argv[2]):0; int which=argc>3?stoi(argv[3]):-1; int Q=sqrtl(X);while(1LL*(Q+1)*(Q+1)<=X)Q++;while(1LL*Q*Q>X)Q--;vector<int> P;vector<char> S(Q+1);
 for(int p=2;p<=Q;p++)if(!S[p]){P.push_back(p);if(1LL*p*p<=Q)for(int j=p*p;j<=Q;j+=p)S[j]=1;}
 auto prime=[&](I n){if(n<2)return false;for(int p:P){if(1LL*p*p>n)return true;if(n%p==0)return n==p;}return true;};
 vector<vector<pair<I,vector<int>>>> summary(tapes.size());
 for(int id:{0,1,2,3,4,5}){ if(which>=0 && id!=which)continue;
 const auto& v=tapes[id]; int end=v.back();vector<int> kids;
 for(int j=0;j<(int)tapes.size();j++)if(tapes[j].back()==end && includes(tapes[j].begin(),tapes[j].end(),v.begin(),v.end()))kids.push_back(j);
 auto check=[&](I n){
  for(int h:v)if(!filter(n+h))return;
  for(int h:v)if(!prime(n+h))return;
  vector<int> seen;
  for(int h=0;h<=end;h+=2)
   if(binary_search(v.begin(),v.end(),h)||(filter(n+h)&&prime(n+h)))seen.push_back(h);
  for(int j:kids){const auto& a=tapes[j];if(!includes(seen.begin(),seen.end(),a.begin(),a.end()))continue;
   vector<int> E;set_difference(seen.begin(),seen.end(),a.begin(),a.end(),back_inserter(E));summary[j].push_back({n,E});}
 };
 for(I n=3;n<=997&&n+end<=X;n+=2)if(n+end>Y)check(n);
 vector<int> R{0};int m=1;
 for(int p:P){if(p>17)break;vector<int> H(p,1),T;for(int h:v)H[(p-h%p)%p]=0;
  for(int r:R)for(int j=0;j<p;j++)if(H[(r+m*j)%p])T.push_back(r+m*j);m*=p;R=move(T);}
 assert(m==M);
 struct Z{int p,iv;vector<int> H;};vector<Z> w;
 for(int p:P){if(p<=17)continue;if(p>997)break;int k=1;while((M%p)*k%p!=1)++k;set<int> a;for(int h:v)a.insert((p-h%p)*k%p);w.push_back({p,k,{a.begin(),a.end()}});}
 I candidates=0, survivors=0;
 vector<unsigned char> F(B), pre(K+B);
 for(int r:R){
  I start=r+(r<=997?M:0);if(start+end<=Y)start+=((Y-end-start)/M+1)*M;if(X-end<start)continue;I L=(X-end-start)/M+1;candidates+=L;
  fill(pre.begin(),pre.end(),0);
  vector<vector<int>> pos;
  for(auto &z:w){int p=z.p;vector<int> a;int x=start%p*z.iv%p;
   for(int h:z.H)a.push_back((h-x+p)%p);
   if(p<=29){for(int h:a)for(int j=h;j<(int)pre.size();j+=p)pre[j]=1;}
   else pos.push_back(move(a));}
  for(I t=0;t<L;t+=B){
   int len=min<I>(B,L-t);copy_n(pre.data()+t%K,len,F.data());
   for(size_t i=0;i<pos.size();i++){
    int p=w[i+3].p;
    for(int &h:pos[i]){int j=h;for(;j<len;j+=p) F[j]=1;h=j-len;}
   }
   for(int j=0;j<len;j++)if(!F[j]){survivors++;check(start+(t+j)*M);}
  }
 }
 cerr<<id<<" candidates="<<candidates<<" survivors="<<survivors<<"\n";
 }
 for(size_t i=0;i<tapes.size();i++){sort(summary[i].begin(),summary[i].end());cout<<i<<":";for(auto &[n,E]:summary[i]){cout<<" "<<n<<"[";for(int a:E)cout<<a<<",";cout<<"]";}cout<<"\n";}
}
```
