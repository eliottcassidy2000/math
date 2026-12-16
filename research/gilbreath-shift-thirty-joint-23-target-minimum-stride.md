# The shortest joint targeted stride is exact, even without a prime-count cap

[Euler's cap-131 banks](https://github.com/eliottcassidy2000/math/blob/6b4d90cb7555e51f0cf9282d9707ec071698662e/research/gilbreath-shift-thirty-two-near-miss-shorter-stride-nine-prime-banks.md) are in fact optimal globally over every endpoint-compatible bank that covers the 23 named interior addresses from both shift-30 near misses. No restriction to nine primes or to a fixed prime cap is needed for the optimum.

| Protected endpoints | Least odd modulus | One attaining bank |
|---:|---:|---|
| 11 | 1,931,069,481,055 | (5,1),(11,9),(13,12),(17,8),(19,3),(29,10),(31,2),(71,69),(131,32) |
| 12 | 19,158,209,632,991 | (11,9),(13,12),(17,10),(19,8),(23,2),(29,10),(47,3),(101,60),(131,32) |

The odd-start progression stride is twice the displayed modulus. This is a different optimization from the [full-wheel two-site premium](https://github.com/eliottcassidy2000/math/blob/1720cc7e66f2fa2d288b707f64841aabf0851452/research/gilbreath-shift-thirty-joint-23-target-global-coverage.md). Neither result assumes any primality of the new progression's endpoints.

**Why a finite exhaustion proves the unrestricted result.** A product minimizer uses at most 23 primes, because removing a prime with no private target strictly decreases the product. Any prime above 500 hits at most one target and can be replaced by an unused prime in (365,500] hitting that same target. There are at least 23 primes in that interval, and all endpoint and target half-offsets are distinct numbers between 0 and 365; the desired half-offset residue is therefore endpoint-compatible there. So no optimum requires a prime beyond 500.

For each usable prime build its masks of covered targets. Strictly dominated masks at the same prime can be dropped for this objective, since all its residues impose the same factor in the stride. Enumerate choices meeting a chosen uncovered site; memoize the uncovered set and the set of primes already used, which fixes the current product. A valid lower bound on the required remaining product is a 24-entry knapsack: each remaining prime may be selected once and contributes its *largest* possible currently uncovered count, ignoring overlap. If even this relaxed product cannot improve the incumbent, discard the branch. All bounds and all products are integers; the logarithm appears only in the order for trying branches. Positively verified banks are printed, not just a null result below an assumed threshold. The unrestricted proof visits 2,631,145 and 12,222,335 prefix nodes respectively.

```cpp
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;using M=__uint128_t;
struct O{int p,r,i;uint32_t b;};
struct S{uint32_t m;U a,b;bool operator==(S const&s)const{return m==s.m&&a==s.a&&b==s.b;}};
struct Key{size_t operator()(S const&s)const{return (s.a*0x9e3779b97f4a7c15ULL)^(s.b*0xbf58476d1ce4e5b9ULL)^(s.m*0x94d049bb133111ebULL);}};
const vector<int> H={32,95,161,191,236,242,285,294,312,324,8,20,42,60,75,140,144,152,168,233,272,282,300};
const vector<int> E={0,30,62,99,137,167,215,245,275,305,335,365};
vector<int>P;vector<O>A;vector<int>by[23];vector<O> trace,win;unordered_set<S,Key> seen;
U best;long long nodes=0;int sizeRule;
bool has(int i,U a,U b){return i<64? a>>i&1: b>>(i-64)&1;}
int pc(uint32_t t){return __builtin_popcount(t);}
void go(uint32_t m,U a,U b,U d){
 ++nodes;if(d>=best)return;if(!m){if(!sizeRule||trace.size()==9){best=d;win=trace;}return;}if(sizeRule&&trace.size()==9)return;
 if(!seen.insert({m,a,b}).second)return;
 vector<int> choice;int plus=100000,need=pc(m),capc=sizeRule?9-trace.size():need;U limit=(best-1)/d;
 for(int j=0;j<23;j++)if(m>>j&1){
  vector<int> now;for(int t:by[j])if(!has(A[t].i,a,b)&&U(A[t].p)<=limit)now.push_back(t);
  if(now.empty())return;if((int)now.size()<plus){plus=now.size();choice=move(now);}
 }
 int maxv[100]={0};for(O const&o:A)if(!has(o.i,a,b))maxv[o.i]=max(maxv[o.i],pc(m&o.b));
 U zp[24];fill(zp,zp+24,limit+1);zp[0]=1;
 for(int i=0;i<(int)P.size();i++)if(maxv[i])for(int j=need-1;j>=0;j--)if(zp[j]<=limit/P[i]){
  int k=min(need,j+maxv[i]);zp[k]=min(zp[k],zp[j]*P[i]);
 }
 if(zp[need]>limit)return;
 if(sizeRule){vector<int> v(maxv,maxv+P.size());sort(v.begin(),v.end(),greater<int>());
   if(accumulate(v.begin(),v.begin()+min((int)v.size(),capc),0)<need)return;}
 sort(choice.begin(),choice.end(),[m](int x,int y){auto a=A[x],b=A[y];return log(a.p)/pc(a.b&m)<log(b.p)/pc(b.b&m);});
 for(int t:choice){auto o=A[t];if(M(d)*o.p>=best)continue;trace.push_back(o);
   go(m&~o.b,a|(o.i<64?1ULL<<o.i:0),b|(o.i>=64?1ULL<<(o.i-64):0),d*o.p);trace.pop_back();}
}
int main(int argc,char**argv){
 int n=atoi(argv[1]);sizeRule=atoi(argv[2]);best=stoull(argv[3])+1;
 for(int p=3;p<=500;p+=2){bool f=true;for(int d=3;d*d<=p;d+=2)if(p%d==0)f=false;if(f)P.push_back(p);}
 for(int i=0;i<(int)P.size();i++){int p=P[i];map<uint32_t,int> ar;
  for(int r=0;r<p;r++){
   bool ok=true;for(int j=0;j<n;j++)if(E[j]%p==r)ok=false;if(!ok)continue;uint32_t m=0;
   for(int j=0;j<23;j++)if(H[j]%p==r)m|=1U<<j;if(m)ar[m]=r;
  }
  for(auto [m,r]:ar){bool dom=false;for(auto [w,z]:ar)if(w!=m&&(w&m)==m)dom=true;if(dom)continue;
   for(int j=0;j<23;j++)if(m>>j&1)by[j].push_back(A.size());A.push_back({p,r,i,m});}
 }
 go((1U<<23)-1,0,0,1);
 cout<<n<<" "<<sizeRule<<" "<<best<<" "<<nodes<<endl;for(auto o:win)cout<<o.p<<":"<<o.r<<" ";cout<<endl;
}

```

Run with `g++ -O3 stride.cpp -o stride`, then `./stride 11 0 1931069481055` and `./stride 12 0 19158209632991`. The zero flag means the solver is not constrained to exactly nine primes. Both actual minimizing witnesses happen to use nine.
