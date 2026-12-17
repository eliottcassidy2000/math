# Actual consecutive primes attain the three-bit minimum span 116

**16,826,490,626,111 is the earliest start of a span-116 marked first-drop pair.** Its prime offsets are exactly

    0, 6, 18, 48, 50, 56, 60, 66, 78, 92, 110, 116.

The half-gap words are (3,6,15,1,3) and (3,6,7,9,3). They agree modulo 8 in every position, have identical full 2-adic valuation triangles, and have different positive first drops: the left edges (3,3,6,1,6) and (3,3,2,1,2) drop first at depths 3 and 2, respectively. The intervening gap between the windows is 4.

The [previous sharp admissible lower bound](https://github.com/eliottcassidy2000/math/blob/3c6d7f8330dd22ab77e2d6b66594184073de29da/research/gilbreath-all-separations-minimizer-count-and-bridge-subdivision.md) says that no shorter physical span is admissible and there are exactly three minimizing tapes. For starts above 13 any actual set of at most 12 marked prime sites is admissible: at small primes use the actual phase, and larger primes have more residues than marked sites. At starts 3, 5, 7, 11, and 13, the six-prime window has no positive first drop at depth at least 2, as replayed in the [span-106 certificate](https://github.com/eliottcassidy2000/math/blob/15c4218032f321b151275cad5f56ed1b783d4004/research/gilbreath-actual-consecutive-span-106-optimum.md). Thus the actual specimen settles the global three-bit marked interior minimum. Combined with the [all-phase span-106 and span-132 records](https://github.com/eliottcassidy2000/math/blob/5c16ee3cb2d4dcf2aefb74f3ba366fd39af1eae7/research/littlewood-gilbreath-actual-span132-optimum-and-earliest-span106.md), the actual minima at precisions 1 to 4 are 106, 106, 116, 132. None concerns the leading prime-2 boundary of Gilbreath's conjecture.

## Every phase, not only preblocked phases

The earlier census excluded all span-116 realizations through endpoint 10^13. Extending to endpoint 10^14 checks **all** starting phases, with no assumption on the size of factors at unmarked sites. The earlier small-prime preblocking exclusions remain correct: at the earliest actual start the omitted offset 90 has least prime divisor 275719. So that start is necessarily outside the previously investigated preblocked wheels.

| Tape | Starts after wheel through 17 | Survive through 997 | All marked sites prime | Consecutive |
|---:|---:|---:|---:|---:|
| 6 | 8,462,126,108 | 341,363 | 9 | 2 |
| 7 | 21,155,315,272 | 743,840 | 14 | 6 |
| 8 | 24,681,201,155 | 899,671 | 13 | 2 |

The window here is (10^13,10^14] by final prime. Tape numbers are zero-based in the previous code. Every odd start is inspected unless a marked site is proved composite by the wheel, trial divisor, or base-two rejection. Exact trial division proves the primality of every retained marked site and decides every unmarked site.

| Start | Tape | Earlier half gaps | Later half gaps | First-drop depths |
|---:|---:|:---|:---|:---|
| 16,826,490,626,111 | 7 | (3,6,15,1,3) | (3,6,7,9,3) | 3, 2 |
| 19,095,913,054,601 | 7 | (3,6,15,1,3) | (3,6,7,9,3) | 3, 2 |
| 23,140,858,919,561 | 7 | (3,6,15,1,3) | (3,6,7,9,3) | 3, 2 |
| 27,622,862,557,001 | 8 | (3,6,7,9,3) | (3,6,15,1,3) | 2, 3 |
| 37,731,534,065,831 | 6 | (1,5,18,1,3) | (1,5,10,9,3) | 3, 2 |
| 40,155,994,030,331 | 6 | (1,5,18,1,3) | (1,5,10,9,3) | 3, 2 |
| 41,504,695,464,041 | 8 | (3,6,7,9,3) | (3,6,15,1,3) | 2, 3 |
| 42,409,612,853,081 | 7 | (3,6,15,1,3) | (3,6,7,9,3) | 3, 2 |
| 48,366,667,156,421 | 7 | (3,6,15,1,3) | (3,6,7,9,3) | 3, 2 |
| 51,859,201,762,751 | 7 | (3,6,15,1,3) | (3,6,7,9,3) | 3, 2 |

## Independent witness verification

This simpler version uses no wheel, strong probable-prime test, or proposed compositeness masks. It replays all 117 integers in each of the ten intervals by trial division with an ordinary sieve of divisors, and verifies the complete valuation profiles and first drops.

```js
const witnesses=[{"n":16826490626111,"id":7,"v":[0,6,18,48,50,56,60,66,78,92,110,116]},{"n":19095913054601,"id":7,"v":[0,6,18,48,50,56,60,66,78,92,110,116]},{"n":23140858919561,"id":7,"v":[0,6,18,48,50,56,60,66,78,92,110,116]},{"n":27622862557001,"id":8,"v":[0,6,18,32,50,56,60,66,78,108,110,116]},{"n":37731534065831,"id":6,"v":[0,2,12,48,50,56,60,62,72,92,110,116]},{"n":40155994030331,"id":6,"v":[0,2,12,48,50,56,60,62,72,92,110,116]},{"n":41504695464041,"id":8,"v":[0,6,18,32,50,56,60,66,78,108,110,116]},{"n":42409612853081,"id":7,"v":[0,6,18,48,50,56,60,66,78,92,110,116]},{"n":48366667156421,"id":7,"v":[0,6,18,48,50,56,60,66,78,92,110,116]},{"n":51859201762751,"id":7,"v":[0,6,18,48,50,56,60,66,78,92,110,116]}];
const max=Math.floor(Math.sqrt(Math.max(...witnesses.map(x=>x.n))+116)),S=new Uint8Array(max+1),P=[];
for(let p=2;p<=max;p++)if(!S[p]){P.push(p);for(let j=p*p;j<=max;j+=p)S[j]=1;}
function factor(x){for(const p of P){if(p*p>x)return x;if(x%p===0)return p;}return x;}
function tri(w){const left=[],profile=[];while(w.length){left.push(w[0]);profile.push(...w.map(z=>z?Math.log2(z&-z):99));w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));}
 return {profile,left,depth:left.findIndex((x,i)=>i&&x<left[i-1])};}
for(const {n,v}of witnesses){
 const F=Array.from({length:117},(_,i)=>factor(n+i));
 if(F.flatMap((p,i)=>p===n+i?[i]:[]).join()!==v.join())throw Error("prime tape: "+n);
 if(n===16826490626111&&F[90]!==275719)throw Error("last guard");
 const g=w=>w.slice(1).map((x,i)=>(x-w[i])/2),A=g(v.slice(0,6)),B=g(v.slice(-6));
 const [R,T]=[A,B].map(tri);
 if(A.some((z,i)=>(z-B[i])%8)||R.profile.join()!==T.profile.join()||R.depth===T.depth||[R,T].some(z=>z.depth<2||!z.left[z.depth]))throw Error("marked first drop");
}
```

## Census replay

Build with g++ -O3 -std=c++17. Run the executable as `./scan 100000000000000 10000000000000 i` with i = 6, 7, 8 (or omit i to process all three). Replace both endpoint arguments by the desired upper and excluded-lower endpoint; the reported census uses the values above. Every progression from the wheel through 17 has a unique first point with endpoint greater than the excluded lower bound. The sieve on its quotient is segmented, and the shared three-prime period is copied into each new buffer before the higher residues continue crossing it. Empty brackets are exact consecutive witnesses; all other bracket entries are extra prime offsets.

```cpp
#include <bits/stdc++.h>
using namespace std;
using I=long long;
using W=unsigned __int128;
const vector<vector<int>> tapes={{0,4,12,30,40,46,60,64,72,82,100,106},{0,4,12,30,40,46,52,60,64,72,82,100,106},{0,4,12,30,40,46,54,60,64,72,82,100,106},{0,4,12,30,40,46,52,54,60,64,72,82,100,106},{0,4,12,22,40,46,60,64,72,90,100,106},{0,4,12,22,40,46,54,60,64,72,90,100,106},{0,2,12,48,50,56,60,62,72,92,110,116},{0,6,18,48,50,56,60,66,78,92,110,116},{0,6,18,32,50,56,60,66,78,108,110,116},{0,2,6,18,62,66,68,72,116,128,132}};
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
 for(int id:{6,7,8}){ if(which>=0 && id!=which)continue;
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
