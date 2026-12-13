# Raw prime gaps at most 14: binary by cut 216

**Exact computer-assisted local bound.** A block of consecutive odd primes with all ordinary gaps at most 14 has no height greater than one in its half-gap triangle by depth **216**, wherever that depth exists. This improves [the archived cutoff 217](https://github.com/eliottcassidy2000/math/blob/20edafeea6ecc84501cebaad2ae5c4f9bcbeb7ce/05-knowledge/results/nemenyi_gilbreath_gap14_binary_by_dyadic_pair_20261212.md) by one row. It does not claim sharpness and does not apply to gaps greater than 14. Subtracting one from the initial half-gaps makes no difference after the first cut.

Use the [archived ternary cutoff at row 83](https://github.com/eliottcassidy2000/math/commit/bffc418a6286735fae73fb61c67bb051b70d2a9f). If a target at depth 216 has height two, its entire depth-83 ancestor row consists of 0 and 2 by extremal rigidity, so its parity vanishes. Write c_j=(p_j−1)/2 mod 2 for the 218 named prime labels of this cone. The row-83 constraint is (1+S)^84 c=0 in that frontier. Another 44 differences gives (1+S)^128 c=0 wherever defined. Thus the **90** comparisons c_j=c_(j+128) for j=0,...,89 are necessary. We exhaust just these comparisons; we do not approximate the integer cap on the surviving actual cones.

The replay below is an independent C++ implementation of the named-join search, caching both successful and unsuccessful normalized shapes. Allowed half-gap steps are 1,...,7. A wheel region is cut whenever successive units have a larger gap. Mark the 128th jump's endpoint and compute every feasible prefix of the exact needed remaining length. The two simultaneously advancing lanes must share their current color at all 90 comparisons. Adding a prime deletes one full residue class in every surviving region; the endpoints may move but a deleted hole cannot create any legal new step. Every lift is considered, up to translation of the entire region, which preserves equality of colors.

| Last prime included | 23 | 29 | 31 | 37 | 41 | 43 | 47 | 53 | 59 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Surviving normalized region shapes | 132 | 124 | 134 | 64 | 40 | 20 | 12 | 4 | 0 |

These are region shapes, not paths. Their count may increase as residue deletions split a region into different viable shapes. Starts at primes up to 59 are checked separately: every corresponding consecutive 217-gap block has a raw gap of 34. For the later starts the sieve applies to every label. Binary closure gives all later depths. This strengthens one bounded-gap portion of the opposite staircase, not an unbounded wedge theorem.

```cpp
#include <bits/stdc++.h>
using namespace std;
using V=vector<int>;
int main(int argc,char**argv){
int H=argc>1?atoi(argv[1]):84,L=128,need=L+H+1,C=7;
V P={3,5,7,11,13,17,19,23},Q={29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101};
int W=1; for(int p:P)W*=p;
vector<unsigned char> ok(W,1);
for(int p:P)for(int j=(p-1)/2;j<W;j+=p)ok[j]=0;
int st=-1,prev=-1;for(int x=0;x<W;x++) if(ok[x]){if(prev>=0&&x-prev>C){st=x;break;}prev=x;}
if(st<0)throw runtime_error("uncut");
auto matches=[&](V const& v){
 int n=v.size();
 vector<V> adj(n);for(int i=0;i<n;i++)for(int j=i+1;j<n&&v[j]-v[i]<=C;j++)adj[i].push_back(j);
 vector<unsigned char> R((L+1)*n);
 vector<int> seen(n*n);int epoch=0;
 V a,b; a.reserve(n*n);b.reserve(n*n);
 for(int s=L;s+H<n;s++){
   fill(R.begin(),R.end(),0);R[s]=1;
   for(int k=1;k<=L;k++)for(int i=s-k;i>=0;i--)for(int j:adj[i])if(R[(k-1)*n+j]){R[k*n+i]=1;break;}
   a.clear();for(int i=0;i+L<=s;i++)if(!((v[i]^v[s])&1)&&R[L*n+i])a.push_back(i*n+s);
   for(int t=0;t<H&&!a.empty();t++){
     b.clear();++epoch; for(int k:a){int i=k/n,j=k%n;
       for(int u:adj[i])if(R[(L-1-t)*n+u])for(int w:adj[j])if(w+H-1-t<n&&!((v[u]^v[w])&1)){
         int z=u*n+w;if(seen[z]!=epoch){seen[z]=epoch;b.push_back(z);}
       }
     }a.swap(b);
   }
   if(!a.empty())return true;
 }
 return false;
};
set<V> live,checked; V ar;
auto insert=[&](V v){if((int)v.size()<need)return;int a=v[0];for(int&x:v)x-=a;if(checked.insert(v).second&&matches(v))live.insert(v);};
for(int x=st;x<st+W;x++)if(ok[x%W]){if(!ar.empty()&&x-ar.back()>C){insert(ar);ar.clear();}ar.push_back(x);}insert(ar);
cout<<H<<" ["<<live.size()<<flush;
for(int p:Q){
 if(live.empty())break;
 set<V> old;swap(old,live);checked.clear();
 for(auto const&v:old)for(int r=0;r<p;r++){
  ar.clear();for(int x:v)if(x%p!=r){if(!ar.empty()&&x-ar.back()>C){insert(ar);ar.clear();}ar.push_back(x);}insert(ar);
 }
 cout<<","<<p<<":"<<live.size()<<flush;
}
cout<<"]\n";
}
```

Run with argument `89`. The output was `89 [132,29:124,31:134,37:64,41:40,43:20,47:12,53:4,59:0]`. The separate small-prime check can be replayed by listing primes through 5000 and testing the next 217 differences from each odd prime at most 59.
