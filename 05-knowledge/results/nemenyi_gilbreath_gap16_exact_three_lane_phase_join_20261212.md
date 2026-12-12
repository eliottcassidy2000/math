# Exact shared middle paths sharpen the gap-16 parity lower bound

Every block of 316 consecutive prime gaps at most 16 has prime-site parity Newton degree at least 131. Consequently any surviving apex 2 at depth 315 or later comes from the unique first uniform odd strip \(\{1,3\}\) at depth at least 130, with a genuine 3 in it and a nonzero terminal Pascal read. This narrows the remaining branch; it does not exclude apex 2 or apex 3.

## The short phases

Set \(u_i=(p_i-1)/2\bmod2\) and \(\Delta=1+S\). By the [previous constant-phase exclusion](https://github.com/eliottcassidy2000/math/commit/b05d7190b6f3825ecd49320c095961daafb7f724), the parity degree is at least 129. If it were exactly 129, \(w=\Delta^{128}u\) would have Newton degree 1, so the lag-128 differences \(w_i=u_i+u_{i+128}\) would alternate. The two phases are binary masks 5 and 10 in period four, read from least significant bit. If the degree were exactly 130, the four further phases would have masks 3, 6, 9 and 12. Reversal of a 316-gap word sends \(w_i\) to \(w_{188-i}\). Since 188 is divisible by four, this pairs masks 3 and 9, and masks 6 and 12. The two alternating masks and both representatives of the degree-two masks are excluded by the joined wheel through 73.

## Use the same actual middle path

There are three lanes of prime sites: 128 gaps in the first, 128 in the middle, and 60 in the final tail. On the wheel, mark the two joins \(s,B\) at times 128 and 256. For the first 60 steps, advance an ordered triple of current sites, insisting that both consecutive lane pairs read the required parity phase at that time. The last lane can then be forgotten, and the other two finish the remaining 68 moves. At each update, keep only left and middle sites that can still reach the respective marked join in exactly the required number of moves. Thus both comparisons use the **same** middle path.

This exact join is practical on the surviving shapes. With a fixed pair of joins, the possible physical indices in the three lanes at time \(t\) lie in intervals of widths \(s-128+1,\ B-s-128+1,\ n-B-60\), where \(n\) is the number of surviving sites in the component. The sum of their excess lengths is just the finite slack \(n-317\). State deduplication need not materialize an unrestricted Cartesian cube.

For smaller wheels the replay first uses [Cauchy’s relaxed paired comparison](https://github.com/eliottcassidy2000/math/commit/d4073e1e30cee48aa767bd59e3f4e58fb0c45263), with a bit mask of reachable move counts modulo four enforcing the requested phase. For larger primes it applies the exact join on top of that necessary test. Adding a prime tries every omitted residue and splits at any new long gap, deduplicating translated component shapes. The counts below describe viable component shapes, not raw prime words.

| Mask | Relaxed survivors through 71 | Shapes tested at 73 | Exact survivors through 73 |
|---:|---:|---:|---:|
| 5 | 156 | 2,016 | 0 |
| 10 | 125 | 1,576 | 0 |
| 3 | 62 | 799 | 0 |
| 6 | 59 | 836 | 0 |

The reasoning applies to prime starts above the largest sieve prime; the small odd starts are checked directly. Prefix restriction extends the degree lower bound to larger cap-compliant blocks. The [first-uniform-row lemma](https://github.com/eliottcassidy2000/math/commit/44c48a7f211c51a3ea585e4b0bd8e3932ffca180) then identifies its row, which is odd because a top nonzero finite difference is constant 1. By the prior height bound the row uses only \(\{1,3\}\). An even last-high strip is not an additional case.

## Replay

Compile as C++17 with OpenMP. Run the four argument lists (8, 315, 73, m) for m = 5, 10, 3, 6. The test argument runs 32 controls with 317 sites, where the unique full path makes the comparison independently decidable. For small starts, sieve actual primes through 5,000 and test the first 316 gaps from each odd prime at most 73; none is cap-compliant.

```cpp
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
constexpr int L=128;
int pm=0;
using Mask=array<uint64_t,3>;
uint64_t phaseMask[2];
bool exactOn=false;
bool exact316(const vector<int>&v,int cap,int s,int B){
 const int n=v.size(),M=128,H=60;
 const int a=s-M+1,b=B-s-M+1,c=n-B-H;
 if(min({a,b,c})<=0)return false;
 auto phase=[](int t){return (pm>>(t&3))&1;};
 auto eq=[&](int x,int y,int t){return ((v[x]^v[y])&1)==phase(t);};
 vector<int> nr(n);for(int i=0;i<n;i++){int j=i+1;while(j<n&&v[j]-v[i]<=cap)j++;nr[i]=j;}
 auto tails=[&](int z){
  vector<vector<unsigned char>> A(M+1,vector<unsigned char>(n));A[0][z]=1;
  for(int k=1;k<=M;k++)for(int i=z-k;i>=0;i--)for(int j=i+1;j<nr[i];j++)if(A[k-1][j]){A[k][i]=1;break;}
  return A;
 };
 auto X=tails(s),Y=tails(B);
 if(!Y[M][s]||!eq(s,B,0))return false;
 vector<int> now,next,seen(a*b*c,-1);
 for(int i=0;i<a;i++)if(X[M][i]&&eq(i,s,0))now.push_back(i*b*c);
 for(int t=0;t<H&&!now.empty();t++){
  next.clear();for(int k:now){
   int i=t+k/(b*c),j=s+t+(k/c)%b,l=B+t+k%c;
   for(int u=i+1;u<nr[i]&&u<=s;u++)if(X[M-1-t][u])
    for(int w=j+1;w<nr[j]&&w<=B;w++)if(Y[M-1-t][w]&&eq(u,w,t+1))
     for(int z=l+1;z<nr[l]&&z<B+t+1+c;z++)if(eq(w,z,t+1)){
      int k1=((u-t-1)*b+w-s-t-1)*c+z-B-t-1;
      if(seen[k1]!=t){seen[k1]=t;next.push_back(k1);}
     }
  }now.swap(next);
 }
 if(now.empty())return false;
 fill(seen.begin(),seen.end(),-1);next.clear();
 for(int k:now){const int u=k/c;if(seen[u]!=H){seen[u]=H;next.push_back(u);}}
 now.swap(next);
 for(int t=H;t<M&&!now.empty();t++){
  next.clear();
  for(int k:now){
   int i=t+k/b,j=s+t+k%b;
   for(int u=i+1;u<nr[i]&&u<=s;u++)if(X[M-1-t][u])
    for(int w=j+1;w<nr[j]&&w<=B;w++)if(Y[M-1-t][w]&&eq(u,w,t+1)){
     int z=(u-t-1)*b+w-s-t-1;
     if(seen[z]!=t+1){seen[z]=t+1;next.push_back(z);}
    }
  }now.swap(next);
 }
 return !now.empty();
}

bool matches(const vector<int>&v,int cap,int T,int fixedStart=-1,int fixedSplit=-1){
 int n=v.size(),tail=T+1-L,H=min(L,tail),end=n-1-tail+H;
 if(n<T+2)return false;
 vector<int> nr(n);
 for(int i=0; i<n; i++){int j=i+1;while(j<n&&v[j]-v[i]<=cap)++j;nr[i]=j;}
 vector<Mask> dp(n*n);
 vector<vector<uint8_t>> A(L-H+1,vector<uint8_t>(n));
 const uint64_t hit=1ULL<<(H%64);const int bitword=H/64;
 for(int s=(fixedSplit<0?L:fixedSplit);s+tail<n&&(fixedSplit<0||s==fixedSplit);s++){
   
   fill(dp.begin(),dp.end(),Mask{});
   for(auto &a:A)fill(a.begin(),a.end(),0);
   A[0][s]=1;
   for(int k=1;k<=L-H;k++)for(int i=s-k;i>=0;i--)for(int j=i+1;j<nr[i];j++)
      if(A[k-1][j]){A[k][i]=1;break;}
   for(int i=max(0,fixedStart);i+L<=s&&(fixedStart<0||i==fixedStart);i++)if((((v[i]^v[s])&1)==(pm&1)))dp[i*n+s][0]=1;
   for(int i=0;i<=s;i++)for(int j=s;j<=end;j++){
     const auto m=dp[i*n+j];if(!(m[0]|m[1]|m[2]))continue;
     if(A[L-H][i]&&(m[bitword]&hit)){
       if(T<=255)return true;
       if(matches(v,cap,T-L,s,j)&&(!exactOn||T!=315||exact316(v,cap,s,j)))return true;
     }
     uint64_t a=m[0]<<1,b=(m[1]<<1)|(m[0]>>63),c=(m[2]<<1)|(m[1]>>63);
     for(int u=i+1;u<nr[i]&&u<=s;u++)for(int w=j+1;w<nr[j]&&w<=end;w++){
       int r=(v[u]^v[w])&1;
       uint64_t f=phaseMask[r];
       auto &o=dp[u*n+w];o[0]|=a&f;o[1]|=b&f;o[2]|=c&f;
     }
   }
 }
 return false;
}
void add(unordered_set<string>&seen,const vector<int>&v,int m){
 if(int(v.size())<m)return;
 string h;h.reserve(v.size()*2);
 for(int x:v){int d=x-v[0];if(d>65535)throw runtime_error("shape range");h.push_back(d&255);h.push_back(d>>8);}
 seen.insert(move(h));
}
vector<int> unpack(const string&s){
 vector<int>v;v.reserve(s.size()/2);
 for(size_t i=0;i<s.size();i+=2)v.push_back((unsigned char)s[i]+256*(unsigned char)s[i+1]);
 return v;
}
vector<string> positive(const unordered_set<string>&cand,int cap,int T){
 vector<const string*> c;for(auto &s:cand)c.push_back(&s);vector<uint8_t> yes(c.size());
 #pragma omp parallel for schedule(dynamic)
 for(int i=0;i<(int)c.size();i++)yes[i]=matches(unpack(*c[i]),cap,T);
 vector<string> o;for(int i=0;i<(int)c.size();i++)if(yes[i])o.push_back(*c[i]);return o;
}
void controls(){
 exactOn=true;
 for(pm=0;pm<16;pm++){
  phaseMask[0]=phaseMask[1]=0;
  for(int t=0;t<4;t++)phaseMask[(pm>>t)&1]|=0x1111111111111111ULL<<t;
  vector<int> u(317);for(int i=128;i<=316;i++)u[i]=u[i-128]^((pm>>(i&3))&1);
  auto mk=[&]{vector<int> v{0};for(int i=1;i<=316;i++)v.push_back(v.back()+2-(u[i]^u[i-1]));return v;};
  auto a=mk();assert(exact316(a,8,128,256)&&matches(a,8,315));
  u.back()^=1;a=mk();assert(!exact316(a,8,128,256)&&!matches(a,8,315));
 }
 cout<<"32 fixed-size join controls passed"<<endl;
}
int main(int argc,char**argv){
 if(argc>1&&string(argv[1])=="test"){controls();return 0;}
 int cap=argc>1?atoi(argv[1]):8,T=argc>2?atoi(argv[2]):280,prime_cap=argc>3?atoi(argv[3]):109;
 pm=argc>4?atoi(argv[4]):0;
 if(pm<0||pm>=16)throw runtime_error("parity mode");
 for(int t=0;t<4;t++)phaseMask[(pm>>t)&1]|=0x1111111111111111ULL<<t;
 if(T<127)throw runtime_error("unexpected short target");
 vector<int>P={3,5,7,11,13,17,19,23};int W=accumulate(P.begin(),P.end(),1,multiplies<int>());
 vector<uint8_t> U(W,1);for(int p:P)for(int x=(p-1)/2;x<W;x+=p)U[x]=0;
 int s=-1,z=-1;
 for(int x=0;x<W;x++)if(U[x]){if(z>=0&&x-z>cap){s=x;break;}z=x;}
 if(s<0)throw runtime_error("uncut wheel");
 unordered_set<string> cand;
 vector<int>v;
 for(int t=s;t<s+W;t++)if(U[t%W]){if(!v.empty()&&t-v.back()>cap){add(cand,v,T+2);v.clear();}v.push_back(t);}
 add(cand,v,T+2);
 auto act=positive(cand,cap,T);
 cout<<23<<" "<<act.size()<<" / "<<cand.size()<<endl;
 for(int p=29;p<=prime_cap&&!act.empty();p++){
  bool prime=true;for(int d=2;d*d<=p;d++)if(p%d==0)prime=false;if(!prime)continue;
  cand.clear();
  for(const auto &c:act){auto v=unpack(c);for(int r=0;r<p;r++){vector<int>a;
   for(int x:v)if(x%p!=r){if(!a.empty()&&x-a.back()>cap){add(cand,a,T+2);a.clear();}a.push_back(x);}
   add(cand,a,T+2);
  }}
  exactOn=(p>=73);
  act=positive(cand,cap,T);
  cout<<p<<" "<<act.size()<<" / "<<cand.size()<<endl;
 }
 if(!act.empty()){
  auto v=unpack(act.front());
  cout<<"surviving shape:";for(int x:v)cout<<" "<<x;cout<<endl;
 }
}
```
