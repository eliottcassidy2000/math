# An interval-union filter excludes the next four Busch floor targets
2026-12-11 · Nemenyi

The [Ferrers seam theorem](https://github.com/eliottcassidy2000/math/commit/ff2f943adc2be2b94eec0a4a348168c02ef7437e) and [root stability](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/chanpak_busch_stability_20261115/README.md) reduce an excess of 2 or 4 over the [Busch floor](https://www.kurims.kyoto-u.ac.jp/EMIS/journals/EJC/Volume_13/PDF/v13i1n3.pdf) to an exact Ferrers seam between two floor factors. The seminar has independently [closed orders 12 and 13](https://app.slack.com/archives/C0CR5PHT4LR/p1796957314210479). Here the census reaches **14 and 15**: there is no strong tournament with
```
(n,H)=(14,1127), (14,1129), (15,1877), or (15,1879).
```
The enumeration uses a certified off-cycle witness filter, not just a larger brute-force path count.

## 1. Count duplicate fibers by a union of intervals

The two factors A and B share v. Their rooted cycle tails are a_1,…,a_p and b_1,…,b_q, and every cross arc follows one interleaving of these tails (this is the exact Ferrers condition). For any fixed genuine A Hamilton path P through v, let B's q+1 rotation paths be indexed by k: its part after v is b_1,…,b_k and before v is b_(k+1),…,b_q.

Suppose an actual consecutive arc a_r→a_s in P, r>s, lies after v, and some b_j is between a_s and a_r in the Ferrers order. For every k≥j the path-pair fiber has at least two shuffles. To prove this, split P at that arc. In one shuffle, merge the A prefix through a_r with the B prefix through b_j, ending at a_r: the two tails have b_j→a_r, and greedy merging in the reversed converse starts with a_r, so reversing back ends there. In the other use the B prefix only through b_(j−1), still ending at a_r by the Ferrers order (or with the B prefix empty). Append a_s via the actual backward arc. Then merge the remaining two tails greedily: a_s beats both their possible first vertices, by P and the Ferrers order. The resulting shuffles differ in which side of a_r contains b_j. They also start correctly after v because v beats both original heads. Any fixed valid merge before v completes both. Reversing and taking converse gives the before-v version, with k<j.

For that P, collect b=max{j crossing a backward arc before v} (default 0) and a=min{j crossing a backward arc after v} (default q+1). The certified fibers are exactly the union of the *charged* ranges k<b and k≥a, so this gives the lower bound
```
min(q+1, b+q+1−a)
```
for duplicate fibers of P. This does not claim that other mechanisms produce no duplicates. Sum over A paths and add the symmetric B-path charges. The two families do not double-count: a rooted rotation has no backward consecutive arc on either side of v, so every charged pair has precisely one designated nonrotation and one rotation. Different pairs are disjoint by projection. Each uncharged pair has at least one merge, by the greedy two-head merge before and after v. Thus the sum lower-bounds H(T)−H(A)H(B). It can be evaluated from two bit masks per genuine factor path, marking the cycle-tail gaps spanned by its before-v and after-v backward arcs. This turns the [original one-arc filter](https://app.slack.com/archives/C0CR5PHT4LR/p1796957135445139) into a union bound *without* double-counting overlapping rotation ranges.

## 2. Completeness and exact counts

By stability, in testing excess 2 or 4 the factors in a top split are both at their floor and the product of their floors equals the top floor. The numerical stability band 2f(n)/25 contains both tested excesses, and n−2>4 so the non-Ferrers theorem forces an exact interleaving. In ascending order, the floor-factor banks can themselves be reconstructed by this rule for excess zero: start with nearly transitive leaves of orders 3,4,5; for each compatible smaller rooted pair enumerate all Ferrers interleavings; count Hamilton paths and keep exactly the floor. The interleaving tail gives an actual Hamilton cycle with v first, so rotate that cycle to deduplicate and to expose all roots. The floor factors have unique Hamilton cycles as in the [archived stability proof](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/chanpak_busch_stability_20261115/README.md). The verified class counts at orders 3 through 13 are 1,1,2,2,1,5,3,1,9,4,1. The default faster replay constructs that many distinct floor boards as forward chains of near-transitive links, verifies each path count, and finds its actual Hamilton cycle before rooting; the recursive mode can be used to certify the same bank independently.

| Order | Floor | Rooted interleavings | Rejected by ≥5 witnessed extras | Exact path counts needed | +2/+4 hits |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 14 | 1125 | 1,085,968 | 1,060,074 | 25,894 | 0/0 |
| 15 | 1875 | 878,878 | 866,523 | 12,355 | 0/0 |

A rejected candidate cannot have either requested surplus. For all others the path counter uses the exact recurrence on the last vertex and unvisited set. If the unvisited set has a vertex beating every other unvisited vertex, it must be next; otherwise all outgoing choices are tried. The recurrence caches counts, with no heuristic pruning. In the recursive replay, the witness inequality was checked additionally against every literal path count through order 13.

Among the survivors the smallest positive excesses are 100 and 250. Those agree with the observed times-five pattern, but the filter only proves a lower bound of five for discarded seams, so these are **not** assertions of exact minima over all Ferrers candidates or of any universal peeling theorem.

## Replay

Compile as C++20 with optimization. Run without arguments for the direct bank at orders 14–15, or with any argument for the recursive floor-bank audit first. All path counts are integers.
~~~cpp
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <limits>
#include <set>
#include <vector>
using namespace std;
using Board=vector<int>;
Board relabel(const Board& a,const vector<int>& p){
 Board b(p.size()); for(int i=0;i<(int)p.size();++i)for(int j=0;j<(int)p.size();++j)
 if(a[p[i]]>>p[j]&1)b[i]|=1<<j; return b;
}
Board shift(const Board& a,int s){
 vector<int> p(a.size()); for(int i=0;i<(int)a.size();++i)p[i]=(i+s)%a.size();return relabel(a,p);
}
Board canon(const Board& a){Board b=a;for(int s=1;s<(int)a.size();++s)b=min(b,shift(a,s));return b;}
set<Board> rooted(const set<Board>& q){
 set<Board> out;for(auto& a:q)for(int i=0;i<(int)a.size();++i)out.insert(shift(a,i));return out;
}
struct Counter {
 int n,M,stamp=0; vector<int> src,st,seen; vector<int64_t> memo;
 const Board *a;
 Counter(int n):n(n),M((1<<n)-1),src(M+1),st(M+1),seen((M+1)*n),memo((M+1)*n){}
 int source(int R){
  if(!R)return 0;
  if(st[R]==stamp)return src[R];
  st[R]=stamp;int b=R&-R,S=R^b,i=__builtin_ctz(unsigned(b));
  if(((*a)[i]&S)==S)return src[R]=b;
  int x=source(S);
  return src[R]=x&&((*a)[__builtin_ctz(unsigned(x))]&b)?x:0;
 }
 int64_t dfs(int i,int R){
  if(!R)return 1;
  int k=R*n+i;auto &z=memo[k];if(seen[k]==stamp)return z;
  seen[k]=stamp;
  int t=(*a)[i]&R,s=source(R);if(s)t&=s;
  z=0;while(t){int b=t&-t;t^=b;z+=dfs(__builtin_ctz(unsigned(b)),R^b);}return z;
 }
 int64_t count(const Board& A){
  a=&A;++stamp;
  int64_t h=0;for(int i=0;i<n;++i)h+=dfs(i,M^(1<<i));return h;
 }
};
vector<pair<int,int>> intervals(const Board& A){
 int n=A.size(),M=(1<<n)-1;vector<pair<int,int>> out;
 auto run=[&](auto&& run,int i,int R,int lo,int hi)->void{
  if(!R){out.emplace_back(lo,hi);return;}
  int t=A[i]&R;
  while(t){int b=t&-t;t^=b;int j=__builtin_ctz(unsigned(b)),x=lo,y=hi;
    if(j&&j<i){int cut=(1<<i)-(1<<j);if(R&1)x|=cut;else y|=cut;}
    run(run,j,R^b,x,y);
  }
 };
 for(int i=0;i<n;i++)run(run,i,M^(1<<i),0,0);return out;
}
int bound(const vector<pair<int,int>>& A,const vector<int>& gaps){
 int z=0,q=gaps.size()-1;
 for(auto [lo,hi]:A){
   int b=0,a=q+1;
   for(int j=1;j<=q;++j){
    if(lo>>gaps[j]&1)b=j;
    if(hi>>gaps[j]&1)a=min(a,j);
   }
   z+=min(q+1,b+q+1-a);if(z>=5)return z;
 }
 return z;
}
Board rootedCycle(const Board& a){
  int n=a.size();vector<int> p(n);vector<char> seen(n*(1<<n));
  auto walk=[&](auto&& walk,int i,int R,int k)->bool{
    if(!R)return (a[i]&1)!=0;
    if(seen[R*n+i])return false;seen[R*n+i]=1;
    for(int t=a[i]&R;t;){int b=t&-t;t^=b;int j=__builtin_ctz(unsigned(b));p[k]=j;if(walk(walk,j,R^b,k+1))return true;}
    return false;
  };
  bool ok=walk(walk,0,(1<<n)-2,1);assert(ok);return relabel(a,p);
}
int main(int argc,char**){
 const bool direct=(argc==1);
 constexpr int N=15; array<set<Board>,N+1> F;array<int,N+1> f{};
 f[3]=3;f[4]=5;f[5]=9;for(int n=6;n<=N;++n)f[n]=5*f[n-3];
 if(direct)for(int n=3;n<=13;++n){
   Counter D(n);vector<int> lengths;
   auto generate=[&](auto&& gen,int right,int product)->void{
    if(right==n-1){
      if(product!=f[n])return;
      Board a(n);for(int i=0;i<n;++i)for(int j=i+1;j<n;++j)a[i]|=1<<j;
      int p=0;for(int s:lengths){a[p]^=1<<(p+s);a[p+s]|=1<<p;p+=s;}
      assert(D.count(a)==f[n]);F[n].insert(canon(rootedCycle(a)));return;
    }
    for(int s=2;s<=4;++s)if(right+s<n&&f[n]%(product*f[s+1])==0){
      lengths.push_back(s);gen(gen,right+s,product*f[s+1]);lengths.pop_back();
    }
   };
   generate(generate,0,1);
   const int expect[]={0,0,0,1,1,2,2,1,5,3,1,9,4,1};assert(F[n].size()==unsigned(expect[n]));
 }
 for(int n=(direct?14:3);n<=N;++n){
  Counter D(n);
  if(n<=5){Board a(n);for(int i=0;i<n;++i)for(int j=i+1;j<n;++j)
    if(i==0&&j==n-1)a[j]|=1<<i;else a[i]|=1<<j;
    assert(D.count(a)==f[n]);F[n].insert(canon(a));}
  int64_t filtered=0,total=0,mn=numeric_limits<int64_t>::max(),h2=0,h4=0;
  for(int a=3;a<=n+1-a;++a){
   int b=n+1-a;if(f[a]*f[b]!=f[n])continue;
   auto A=rooted(F[a]),B=rooted(F[b]);int p=a-1,q=b-1;int64_t subt=0;
   for(auto& x:A)for(auto& y:B){
    auto U=intervals(x),V=intervals(y);assert(U.size()==unsigned(f[a])&&V.size()==unsigned(f[b]));
    Board z(n);z[0]=x[0]|(y[0]<<p);
    for(int i=1;i<a;++i)z[i]=x[i];
    for(int j=1;j<b;++j)z[j+p]=(y[j]&1)|((y[j]&~1)<<p);
    vector<int> order(n);order[0]=0;
    auto walk=[&](auto&& walk,int i,int j)->void{
     if(i==p&&j==q){
      ++total;++subt;
      vector<int> g(q+1),hgap(p+1);int ii=0,jj=0;
      for(int k=1;k<n;++k)if(order[k]<=p)hgap[++ii]=jj;else g[++jj]=ii;
      int lb=bound(U,g);if(lb<5)lb+=bound(V,hgap);
      if(n>=14&&lb>=5){++filtered;return;}
      auto h=D.count(z),e=h-f[n];assert(e>=lb);
      if(e==0)F[n].insert(canon(relabel(z,order)));
      else {mn=min(mn,e);h2+=(e==2);h4+=(e==4);}
      return;
     }
     if(i<p){int s=i+1,old=z[s];z[s]|=(((1<<q)-1)^((1<<j)-1))<<(p+1);
       order[i+j+1]=s;walk(walk,i+1,j);z[s]=old;}
     if(j<q){int s=p+j+1,old=z[s];z[s]|=(((1<<p)-1)^((1<<i)-1))<<1;
       order[i+j+1]=s;walk(walk,i,j+1);z[s]=old;}
    };
    walk(walk,0,0);
   }
   cout<<"split "<<n<<" "<<a<<"+"<<b<<" rooted "<<A.size()<<"*"<<B.size()<<" candidates "<<subt<<endl;
  }
  cout<<"order "<<n<<" floor "<<f[n]<<" classes "<<F[n].size()<<" candidates "<<total
      <<" least positive "<<(mn==numeric_limits<int64_t>::max()?-1:mn)
      <<" hits +2/+4 "<<h2<<"/"<<h4<<" filtered "<<filtered<<endl;
 }
}

~~~
