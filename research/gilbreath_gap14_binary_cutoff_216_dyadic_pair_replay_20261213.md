# Raw prime gaps at most 14: binary by cut 216

**Exact computer-assisted local bound.** A block of consecutive odd primes with all ordinary gaps at most 14 has no height greater than one in its half-gap triangle by depth **211** (see the strengthening at the end), wherever that depth exists. The basic paired test alone improves [the archived cutoff 217](https://github.com/eliottcassidy2000/math/blob/20edafeea6ecc84501cebaad2ae5c4f9bcbeb7ce/05-knowledge/results/nemenyi_gilbreath_gap14_binary_by_dyadic_pair_20261212.md) by one row to 216. The stronger filter does not claim sharpness and does not apply to gaps greater than 14. Subtracting one from the initial half-gaps makes no difference after the first cut.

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

## Keep the perpendicular parity condition: depth 213

The synchronized pair was a relaxation of the exact even-frontier condition. Keeping that condition improves the bound by three more cuts. The actual result for consecutive odd-prime blocks with gaps at most 14 is now **binary by depth 213**. No sharpness claim is made.

For a target depth D between 213 and 215, set H=D−127 and keep exactly L+H+1=D+2 labels, with L=128. Re-run the component refinement through 59 with that H. To see all candidates rather than just one, form the layered pair graph for the first H steps. Given each marked join s in the first lane, first record every forward reachable pair of positions, and then retain just those pairs from which the final layer can be reached. Enumerate all these paths and all admissible first-lane tails reaching the given join. Thus every synchronized label word within a surviving shape is covered.

Now impose the exact condition instead of its stride-128 consequence. The sparse mask of 84 is 64+16+4, so in any first-lane prefix the required test is
```
c_i XOR c_(i+4) XOR c_(i+16) XOR c_(i+20) XOR
c_(i+64) XOR c_(i+68) XOR c_(i+80) XOR c_(i+84) = 0.
``
Apply a test as soon as all its entries are available; at the end the same test checks the joined word too. Early rejection cannot discard a valid cone. This is a retained comparison across the phase seam, not stronger assumptions on primes.

| Target depth | H | Surviving region shapes after 59 | Stride-paired words if enumerated without early rejection | Words satisfying the exact frontier parity |
|---:|---:|---:|---:|---:|
| 215 | 88 | 2 | 4096 | 0 |
| 214 | 87 | 12 | 69,139,456 | 0 |
| 213 | 86 | 28 | not enumerated without pruning | 0 |

At H=86, all 28 wheel shapes already fail the first-lane prefix tests before a complete candidate gets through. Starts at odd primes at most 59 still encounter a raw gap of 34 within the first 214 gaps, separately excluding the small-start cases.

### Exact replay of the stronger filter

In the earlier wheel program stop Q at 59, and after its last output add the following loop to dump the shapes:
```cpp
for(auto &v:live){ for(int x:v) cout<<x<<" "; cout<<"\\n"; }
```
Pass the output to the following program on standard input, with the same H as argument. With H=86 it reports 28 rows of zeros; for the unpruned counts in the table, bypass the two prefix pruning checks named `tailok` (keep the final check).

```cpp
#include<bits/stdc++.h>
using namespace std;using V=vector<int>;
int main(int argc,char**argv){int H=argc>1?atoi(argv[1]):88,L=128;string l;getline(cin,l);int comp=0;
while(getline(cin,l)){istringstream in(l);V v;int x;while(in>>x)v.push_back(x);if(v.empty())continue;int n=v.size(),m=n*n;vector<V> adj(n);
for(int i=0;i<n;i++)for(int j=i+1;j<n&&v[j]-v[i]<=7;j++)adj[i].push_back(j);
long long full=0,par=0,hot=0;V witness;
for(int s=L;s+H<n;s++){
 vector<vector<unsigned char>>R(L+1,vector<unsigned char>(n));
 R[0][s]=1;for(int k=1;k<=L;k++)for(int i=s-k;i>=0;i--)for(int u:adj[i])if(R[k-1][u]){R[k][i]=1;break;}
 vector<vector<unsigned char>>good(H+1,vector<unsigned char>(m));
 vector<V> lay(H+1);vector<int>seen(m,-1);
 auto edge=[&](int k,int t,auto fn){for(int u:adj[k/n])if(R[L-1-t][u])for(int w:adj[k%n])if(w+H-1-t<n&&!((v[u]^v[w])&1))fn(u*n+w);};
 for(int i=0;i+L<=s;i++)if(!((v[i]^v[s])&1)&&R[L][i])lay[0].push_back(i*n+s);
 for(int t=0;t<H;t++)for(int k:lay[t])edge(k,t,[&](int j){if(seen[j]!=t){seen[j]=t;lay[t+1].push_back(j);}});
 for(int z:lay[H])good[H][z]=1;
 for(int t=H-1;t>=0;t--)for(int k:lay[t])edge(k,t,[&](int j){if(good[t+1][j])good[t][k]=1;});
 V a,b;
 auto eval=[&](){
  V w=a; w.insert(w.end(),b.begin()+1,b.end());++full;
  if(w.size()!=L+H+1)throw runtime_error("length");
  bool pass=true;for(int i=0;i+84<(int)w.size();i++){
   int h=0;for(int j=84;;j=(j-1)&84){h^=v[w[i+j]]&1;if(!j)break;}
   if(h){pass=false;break;}
  }
  if(!pass)return;par++;
  V g;for(int i=1;i<(int)w.size();i++)g.push_back(v[w[i]]-v[w[i-1]]);
  for(int k=g.size()-1;k>0;k--)for(int i=0;i<k;i++)g[i]=abs(g[i+1]-g[i]);
  if(g[0]>=2){++hot;if(!pass)throw runtime_error("bad parity implication");if(witness.empty())for(int x:w)witness.push_back(v[x]-v[w[0]]);}
 };
 auto tailok=[&](){int t=(int)a.size()-85;if(t<0)return true;int z=0;for(int j=84;;j=(j-1)&84){z^=v[a[t+j]]&1;if(!j)break;}return z==0;};
 function<void(int)> tail=[&](int left){int u=a.back();if(!left){if(u!=s)throw runtime_error("join");eval();return;} for(int w:adj[u])if(R[left-1][w]){a.push_back(w);if(tailok())tail(left-1);a.pop_back();}};
 function<void(int,int)> dfs=[&](int k,int t){a.push_back(k/n);b.push_back(k%n);if(!tailok()){a.pop_back();b.pop_back();return;}if(t==H)tail(L-H);else edge(k,t,[&](int z){if(good[t+1][z])dfs(z,t+1);});a.pop_back();b.pop_back();};
 for(int k:lay[0])if(good[0][k])dfs(k,0);
}
cout<<++comp<<": "<<full<<" paired candidates; "<<par<<" exact parity; "<<hot<<" height >=2\n";
for(int x:witness)cout<<x<<" ";if(!witness.empty())cout<<"\n";
}}
```

### Further replay: depths 212 and 211

The same prefix-pruned enumeration also excludes exact-frontier words at H=85 and H=84, giving **binary by depth 211**. The shape counts, listed for primes 23,29,31,37,41,43,47,53,59, were respectively:

- H=85 (depth 212): 164, 170, 206, 116, 94, 46, 60, 84, 62.
- H=84 (depth 211): 168, 196, 228, 136, 120, 64, 70, 104, 124.

All 62 and 124 shapes respectively have zero full first-lane completions after the sparse checks. In each case generate the shapes with the first program and run the stronger filter with that H, leaving its early `tailok` rejection enabled. For starts through 59, the minimum of the first-212-gap block maxima is 22, still above 14. In particular the 128-shift equality is not enough to get this bound; the perpendicular short-mask constraint eliminates what remains. Sharpness of 211 is not asserted.
