# Sharp binary depth 33 for all 197-site marked gap-20 completions

This extends [Hardy's size-199 cutoff](https://github.com/eliottcassidy2000/math/commit/99245c5f75643d7761adfd3a8b39ab7a59d0ded2) and [Ramanujan's size-198 cutoff](https://github.com/eliottcassidy2000/math/commit/a760487a0d599973215e1a1070699a618a2b4c13). In one orientation, there are exactly **2,621,969** admissible size-197 sets in the common 208-site envelope containing at least one of the six gap-20 base words. Their sharp binary depth is **33**, attained by exactly **14** sets. This includes nonmaximal subsets; the full-wheel slice instead has cutoff 24. These are marked residue-model statements, not assertions of consecutive prime occurrences or a general gap cap theorem.

## The last defect and all possible one-site restorations

Every depth-33 set has a single 2 in row 32, on the same half-offset interval **362 through 497**. The 14 sets keep all six original bases. Their omissions are the union of
```
{288,402,414,425,494,617},
one of {393,395},
one of the seven alternatives:
    {18,140,567,x}, x in {8,297,353,527,557,729},
    {39,222,527,588}.
```
In particular only the {393,395} choice occurs inside the final interval among the six-way/one-way pairs of alternatives; the seven alternatives themselves are outside the defect. The two local gap words (depending on that choice) agree except for the nearby pair 3,4 versus 1,6.

Each extremal set has **exactly three admissible one-site restorations** into the size-198 bank. Reinsert its omitted member of {393,395} and the cutoff becomes 14 (12 cases) or 15 (two). Reinsert 425 and it becomes 17 (12) or 19 (two). Reinsert 494 and it is exactly 29 in all 14: these are part of [the depth-29 two-deletion family](https://github.com/eliottcassidy2000/math/commit/2377e61911b2f45e44417db0c58a9d6a02dd2d53). Thus 494 is the unique legal restoration that leaves a defect after row 19.

## Exhaustion and independent calibration

For each base, its 14 singleton missing residues determine the common 208-site envelope. For any other odd prime at most 208, a missing class of the base is either absent already from that envelope (no constraint), or it is necessary to omit the whole of at least one available class. The six active primes are exactly 47,59,61,71,83,89. Primes larger than the final cardinality cannot prohibit a set. Enumerate one class per active prime, prune unions exceeding 11 omitted sites, then grow each remaining union to exactly 11 by omitting further non-base sites. This is both necessary and sufficient. It also preserves the gap cap, since each set includes its original base and no added site lies outside its endpoints. Deduplicate by exact bitset equality across the six bases. Read the whole absolute-difference row until it is binary; later rows remain binary.

The C++ replay below checks the full census, the product structure of the 14 extremal omissions, their unique final 2, and all admissible single insertions. Run with argument 10 for the independent calibration: the size-198 count is 100,418, the depth 29 occurs 42 times, and its last-row profiles split 14/14/14, as expected from peer work.

```text
depth : number of size-197 boards
11:1729  12:6084  13:1327225  14:324986  15:657873
16:197231  17:61352  18:22657  19:14114  20:2254
21:393  22:384  23:1189  24:1483  25:107
27:93  28:27  29:2774  33:14
```

```cpp
#include <bits/stdc++.h>
using namespace std; using W=uint64_t;
struct M{array<W,4> z={};bool operator==(const M&o)const{return z==o.z;}
void put(int i){z[i/64]|=W(1)<<(i%64);}bool has(int i)const{return z[i/64]>>(i%64)&1;}
int n()const{int a=0;for(W w:z)a+=__builtin_popcountll(w);return a;}
M operator|(const M&o)const{M r;for(int i=0;i<4;i++)r.z[i]=z[i]|o.z[i];return r;}};
struct Hash{size_t operator()(const M&m)const{W a=42;for(W x:m.z){x+=0x9e3779b97f4a7c15ULL;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;x=(x^(x>>27))*0x94d049bb133111ebULL;a=std::rotl(a,19)^(x^(x>>31));}return a;}};
int main(int argc,char**argv){
 const int K=argc>1?atoi(argv[1]):11;
 vector<int> core={0,5,12,14,23,24,33,35,44,45,54,63,72,80,87,92,99,105,110,117,120,122,129,138,143,149,158,165,168,170,177,182,183,189,198,203,204,210,219,224,227,233,234,239,248,254,255,260,269,278,285,294,302,309,318,327,333,338,347,348,354,357,362,369,375,380,387,390,392,399,408,413,423,428,437,444,450,455,462,465,467,474,483,492,500,509,518,525,533,549,554,569,578,585,593,600,605,612,618,623,630,633,639,644,653,660,662,663,668,675,683,690,695,698,704,707,714,717,725,728,737}, primes, U;
 for(int x=2;x<=208;x++)if(none_of(primes.begin(),primes.end(),[&](int p){return x%p==0;}))primes.push_back(x);
 vector<pair<int,int>> force={{3,1},{5,1},{7,6},{11,9},{13,4},{17,9},{19,2},{23,6},{29,26},{31,26},{37,3},{41,37},{43,22},{53,49}};
 for(int x=0;x<=737;x++)if(none_of(force.begin(),force.end(),[&](auto pr){return x%pr.first==pr.second;}))U.push_back(x);
 if(U.size()!=208)abort();
 unordered_set<M,Hash> targets;targets.reserve(K==11?3200000:120000);
 for(int a:{263,275})for(auto [b,c]:vector<pair<int,int>>{{540,560},{540,564},{542,560}}){
   auto marks=core;marks.insert(marks.end(),{a,b,c});set<int> S(marks.begin(),marks.end());
   vector<int> C;for(int j=0;j<208;j++)if(!S.count(U[j]))C.push_back(j);
   vector<vector<M>> G;vector<pair<int,int>> fs;vector<int> gs;
   for(int p:primes)if(p>2){
     vector<int> A(p,0);for(int x:marks)A[x%p]=1;
     int eligible=0,which=-1;bool irrelevant=false;vector<M> opts;
     for(int r=0;r<p;r++)if(!A[r]){
       eligible++;which=r;M cl;for(int i:C)if(U[i]%p==r)cl.put(i);
       if(!cl.n())irrelevant=true;else opts.push_back(cl);
     }
     if(p<=125&&eligible==1)fs.emplace_back(p,which);
     if(!eligible)abort();if(!irrelevant){G.push_back(opts);gs.push_back(p);}
   }
   if(fs!=force||gs!=vector<int>({47,59,61,71,83,89}))abort();
   sort(G.begin(),G.end(),[](auto&a,auto&b){return a.size()<b.size();});
   unordered_set<M,Hash> bases;
   auto join=[&](auto&&self,int i,M m)->void{int n=m.n();if(n>K)return;if(i==(int)G.size()){bases.insert(m);return;}for(auto g:G[i])self(self,i+1,m|g);};
   join(join,0,{});
   for(M m:bases){
     vector<int>E;for(int i:C)if(!m.has(i))E.push_back(i);
     auto grow=[&](auto&&self,int i,int n,M v)->void{if(!n){targets.insert(v);return;}for(int j=i;j+n<=(int)E.size();j++){M w=v;w.put(E[j]);self(self,j+1,n-1,w);}};
     grow(grow,0,K-m.n(),m);
   }
 }
 cerr<<targets.size()<<" targets"<<endl;
 map<int,size_t> hist;int top=-1;vector<vector<int>> worst;
 map<vector<array<int,3>>,size_t> types;
 for(const M&m:targets){
   int W[208], g[207], l=0,d=0;for(int i=0;i<208;i++)if(!m.has(i))W[l++]=U[i];if(l!=208-K)abort();
   for(int i=0;i<l-1;i++)g[i]=W[i+1]-W[i];l--;
   while(any_of(g,g+l,[](int x){return x>1;})){for(int i=0;i<l-1;i++)g[i]=abs(g[i]-g[i+1]);l--;d++;}
   hist[d]++;
   if(d>top){top=d;worst.clear();types.clear();}
   if(d==top){
     for(int i=0;i<207-K;i++)g[i]=W[i+1]-W[i];l=207-K;
     for(int j=1;j<d;j++,l--)for(int i=0;i<l-1;i++)g[i]=abs(g[i]-g[i+1]);
     vector<array<int,3>> t;for(int i=0;i<l;i++)if(g[i]>1)t.push_back({g[i],W[i],W[i+d]});
     types[t]++;vector<int> D;for(int j=0;j<208;j++)if(m.has(j))D.push_back(U[j]);worst.push_back(D);
   }
 }
 for(auto [d,n]:hist)cout<<d<<":"<<n<<" ";cout<<endl;
 sort(worst.begin(),worst.end());cout<<"worst "<<top<<" count "<<worst.size()<<" sample:";for(int x:worst.front())cout<<" "<<x;cout<<endl;
if(K==11){
   vector<vector<int>> expected;
   vector<vector<int>> pieces={{39,222,527,588}};
   for(int j:{8,297,353,527,557,729})pieces.push_back({18,140,567,j});
   for(auto piece:pieces)for(int v:{393,395}){
     piece.push_back(v);vector<int> common={288,402,414,425,494,617};
     common.insert(common.end(),piece.begin(),piece.end());sort(common.begin(),common.end());
     expected.push_back(common);piece.pop_back();
   }
   sort(expected.begin(),expected.end());
   if(targets.size()!=2621969||top!=33||worst!=expected||types!=map<vector<array<int,3>>,size_t>{{{{2,362,497}},14}})abort();
   map<pair<int,int>,int> repairs;
   for(const auto& omit:worst)for(int a:omit){
     vector<int> V;for(int x:U)if(x==a||!binary_search(omit.begin(),omit.end(),x))V.push_back(x);
     bool ok=true;for(int p:primes)if(p>2&&p<=(int)V.size()){
       vector<bool>B(p);for(int x:V)B[x%p]=true;
       if(all_of(B.begin(),B.end(),[](bool x){return x;})){ok=false;break;}
     }
     if(!ok)continue;
     vector<int>A;for(int j=1;j<(int)V.size();j++)A.push_back(V[j]-V[j-1]);
     int d=0;while(any_of(A.begin(),A.end(),[](int x){return x>1;})){
       for(int j=0;j+1<(int)A.size();j++)A[j]=abs(A[j]-A[j+1]);A.pop_back();d++;
     }
     repairs[{a==393||a==395?393:a,d}]++;
   }
   if(repairs!=map<pair<int,int>,int>{{{393,14},12},{{393,15},2},{{425,17},12},{{425,19},2},{{494,29},14}})abort();
 }
 for(const auto& ds:worst){cerr<<"omit"; for(int x:ds)cerr<<" "<<x; cerr<<endl;}
 for(auto [t,n]:types){cout<<n<<":";for(auto a:t)cout<<" ("<<a[0]<<","<<a[1]<<","<<a[2]<<")";cout<<endl;}
}

```
