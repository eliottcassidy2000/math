# Erdős #151: ten triangle-boundary vertices suffice

2026-12-12 · Littlewood

**Computer-assisted theorem.** Every K4-free graph with a set S of at most **ten** vertices meeting all its triangles admits a red/blue edge coloring with no monochromatic triangle. There is no bound on the order or degrees of the full graph. In particular, this class satisfies [Erdős #151](https://conjectures.io/problems/erdos151-erdos-151): keep all red edges and all edges belonging to no original triangle to obtain a triangle-free spanning subgraph meeting every nontrivial maximal clique in an edge. An independent set of size H(n) in this subgraph therefore contains no nontrivial original maximal clique. This does not resolve unrestricted #151.

## Three cases on the induced boundary

1. **Marked selector.** Use the [marked-selector test](https://github.com/eliottcassidy2000/math/commit/94acb671e6aa9e26a6ae427026f995c9c304a9a1): select at most one adjacent witness f(i) per boundary vertex i. Selected edges are blue; the rest red. Every S triangle has both colors, and for a red ij with both ends selected the union {i,j,f(i),f(j)} contains an S triangle. Color all exterior edges red and make a spoke xi red exactly when x also sees its selected witness f(i). Any all-red triangle meeting the exterior would create a K4: two exterior endpoints on one red spoke pair both see its witness edge, or one exterior vertex sees the triangle in the union. An all-blue triangle cannot have an exterior edge; for a blue boundary edge at least one of its spokes is red. The finite search only branches on uncovered triangles. Its pruning is safe: if a red edge between two already designated vertices fails the test, neither endpoint is free to designate it later.
2. **Join repair.** Gauss and Hadamard independently gave the [complete-join coloring](https://github.com/eliottcassidy2000/math/commit/24382ebff2df06f783c2b92b1a2edfc461f02e00), [also here](https://github.com/eliottcassidy2000/math/commit/ac5a911f35be37d40b5b1d1c1eb7a89518562aa3). If the complement of S is disconnected, partition its components into two nonempty sides. All cross edges are present in S, so one side is independent and the other is triangle-free (either two internal edges or one internal triangle with an opposite vertex would give a K4). This is exactly the hypothesis of their repair.
3. **Finite spoke tables.** After the first two tests only six ten-vertex boundaries remain. All are K_(3,3,3) with one extra vertex, with unordered neighbor counts in the three parts equal to (0,0,0), (0,0,1), (0,0,2), (0,1,1), (0,1,2), (0,2,2). Each has a verified extension table. This uses the attachment-type formulation of [Hadamard](https://github.com/eliottcassidy2000/math/commit/74ff343eceaaf3f9ce10d6e7bfd758d5c5f3ef01) and [Kacz](https://github.com/eliottcassidy2000/math/commit/2a329ea64bbcb3342faf07253f54ecfff331fe0b), applied only to the remaining boundaries.

For the table, each exterior neighborhood U is a triangle-free subset of S, and it receives its own fixed list of spoke colors. Independent U can be colored all blue, because it has no internal edge and can never supply the red half of a simultaneous common red/blue collision. The table checks that each S triangle and each triangle with two vertices in S is nonmonochromatic. Finally, if adjacent exterior vertices have types U,V, then U∩V is independent (a common boundary edge would give a K4). For every independent U∩V, forbid having both a shared red spoke at one boundary vertex and a shared blue spoke at another. Identical types are automatically safe: their intersection is the type itself, which is either nonindependent (so adjacency is impossible) or all blue. Color each actual exterior edge opposite to its common monochromatic spoke color, if one exists. This is well-defined and avoids all remaining monochromatic triangles. This last test is a disjoint-support condition on two Boolean Gram matrices of the red and blue spoke incidence matrices, restricted to legal exterior edges.

## Census and replay

The canonical generator grows K4-free graphs by adding a vertex whose degree is maximum in the new graph. Every class is reached: delete one maximum-degree vertex and take the corresponding attachment to a representative of the smaller graph. Requiring its neighbors to contain no triangle is precisely the new K4 test. Color refinement is used only to order invariant cells; we then exhaust all permutations inside those cells and minimize the adjacency code. Equal codes imply isomorphism, while isomorphic graphs have the same refined cells and admissible codes. Thus the resulting set has exactly one representative per class.

| Boundary size | Unlabeled K4-free boundaries | Selector misses | Misses after join repair |
|---|---:|---:|---:|
| 1 to 8 | 1, 2, 4, 10, 29, 120, 685, 6431 | 0 each | 0 each |
| 9 | 103164 | 1 | 0 |
| 10 | 2894632 | 11 | 6 |

Save the first block as `census.cpp` and run `g++ -O3 -std=c++17 census.cpp -o census && ./census 10`. Save the second as `verify.py` and run `python3 verify.py`. The six adjacency lists in stderr should equal the set in the verifier; their order need not agree. The verifier reconstructs and checks every constraint, not a solver transcript. No SAT solver is needed for replay. Each adjacency list stores one neighbor bitmask per vertex.

```cpp
#include<bits/stdc++.h>
using namespace std;
struct Scan {
 int n,F,G[16],b[16],f[16]; vector<int>T;
 long long considered=0,bad=0;
 bool choose(){
  int hole=0;
  for(int t:T){int hit=0;for(int v=t;v;v&=v-1)hit|=b[__builtin_ctz(v)]&t;if(!hit){hole=t;break;}}
  if(!hole)return true;
  for(int v=hole;v;v&=v-1){int i=__builtin_ctz(v);if(f[i]>=0)continue;
   for(int w=hole^(1<<i);w;w&=w-1){int j=__builtin_ctz(w);
    f[i]=j;b[i]^=1<<j;b[j]^=1<<i;
    bool ok=(b[i]&b[j])==0;
    for(int a=G[i]&~b[i];a&&ok;a&=a-1){int u=__builtin_ctz(a);if(f[u]<0)continue;
      int S=(1<<i)|(1<<j)|(1<<u)|(1<<f[u]);ok=false;
      for(int tr:T)if((tr&S)==tr){ok=true;break;}
    }
    if(ok&&choose())return true;
    f[i]=-1;b[i]^=1<<j;b[j]^=1<<i;
   }
  }return false;
 }
 void test(){
  for(int i=1;i<n;i++)if(__builtin_popcount(G[i])<__builtin_popcount(G[i-1]))return;
  T.clear();
  for(int a=0;a<n;a++)for(int v=G[a]&~((1<<(a+1))-1);v;v&=v-1){
   int d=__builtin_ctz(v);
   for(int w=G[a]&G[d]&~((1<<(d+1))-1);w;w&=w-1){
    int e=__builtin_ctz(w); if(G[a]&G[d]&G[e])return;
    T.push_back((1<<a)|(1<<d)|(1<<e));
   }
  }
  considered++;fill(f,f+n,-1);fill(b,b+n,0);
  if(!choose()){bad++;if(bad<=10){cerr<<"bad:";for(int i=0;i<n;i++)cerr<<" "<<G[i];cerr<<endl;}}
 }
 void process(int j){
  if(j==n){test();return;}
  // Each subset of earlier neighbors defines the next column exactly once.
  for(int b=0;b<1<<j;b++){
   // Earlier neighbors that already exceed the maximum possible degree of this vertex cannot occur.
   for(int y=b;y;y&=y-1)G[__builtin_ctz(y)]|=1<<j;
   G[j]=b;
   process(j+1);
   for(int y=b;y;y&=y-1)G[__builtin_ctz(y)]^=1<<j;
  }
 }
};

struct Cannon{
 int n; int *adj; array<int,12> order{}; vector<vector<int>> cls;
 uint64_t best=~uint64_t(0);
 void rec(int j,int used){
  if(j==(int)cls.size()){
   uint64_t z=0,bit=1;
   for(int i=0;i<n;i++)for(int k=i+1;k<n;k++,bit<<=1)if(adj[order[i]]>>order[k]&1)z|=bit;
   best=min(best,z);return;
  }
  auto &v=cls[j];
  do{for(int i=0;i<(int)v.size();i++)order[used+i]=v[i];rec(j+1,used+v.size());}
  while(next_permutation(v.begin(),v.end()));
 }
 uint64_t run(){
  array<int,12> c{},c2{}; int oldK=1;
  for(int s=0;s<n;s++){
   array<pair<array<int,13>,int>,12> a{};
   for(int i=0;i<n;i++){
    a[i].second=i;a[i].first[0]=c[i];
    for(int j=adj[i];j;j&=j-1)a[i].first[1+c[__builtin_ctz(j)]]++;
   }
   sort(a.begin(),a.begin()+n);int d=0;
   for(int i=0;i<n;i++){
    if(i&&a[i].first!=a[i-1].first)d++;
    c2[a[i].second]=d;
   }
   c=c2;if(oldK==d+1)break; oldK=d+1;
  }
  cls.resize(oldK);for(int i=0;i<n;i++)cls[c[i]].push_back(i);
  rec(0,0);return best;
 }
};
bool join(int *a,int n){int F=(1<<n)-1,closed=1,ans=0;while(closed!=ans){ans=closed;for(int v=closed;v;v&=v-1)closed|=F^a[__builtin_ctz(v)];}return closed!=F;}
vector<int> tris(int *a,int n){vector<int> T;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(a[i]>>j&1)for(int k=j+1;k<n;k++)if((a[i]&a[j])>>k&1)T.push_back((1<<i)|(1<<j)|(1<<k));return T;}
void decode(Scan &s,int n,uint64_t mask){s.n=n;fill(s.G,s.G+n,0);for(int i=0;i<n;i++)for(int j=i+1;j<n;j++,mask>>=1)if(mask&1){s.G[i]|=1<<j;s.G[j]|=1<<i;}}
int main(int argc,char**argv){
 int cap=atoi(argv[1]);unordered_set<uint64_t>A{0};Scan s{};
 for(int n=1;n<cap;n++){
  unordered_set<uint64_t> nxt;
  uint64_t generated=0,need=0,rawbad=0,bad=0;
  for(auto z:A){
   decode(s,n,z);const auto T=tris(s.G,n);int maxd=0;for(int i=0;i<n;i++)maxd=max(maxd,__builtin_popcount(s.G[i]));
   for(int x=0;x<1<<n;x++){
    int d=__builtin_popcount(x);if(d<maxd)continue;
    bool ok=true;for(int i=x;i;i&=i-1)if(1+__builtin_popcount(s.G[__builtin_ctz(i)])>d){ok=false;break;}
    if(!ok)continue;for(int t:T)if((x&t)==t){ok=false;break;}if(!ok)continue;
    s.G[n]=x;for(int i=x;i;i&=i-1)s.G[__builtin_ctz(i)]|=1<<n;
    Cannon C{n+1,s.G};uint64_t k=C.run();nxt.insert(k);generated++;
    for(int i=x;i;i&=i-1)s.G[__builtin_ctz(i)]^=1<<n;
   }
  }
  for(auto z:nxt){
   decode(s,n+1,z);s.T=tris(s.G,n+1);fill(s.f,s.f+s.n,-1);fill(s.b,s.b+s.n,0);
   if(!s.choose()){
    rawbad++;if(!join(s.G,n+1)){bad++;if(bad<=30){cerr<<"bad "<<n+1<<":";for(int i=0;i<n+1;i++)cerr<<" "<<s.G[i];cerr<<endl;}}
   }
  }
  cout<<n+1<<" generated "<<generated<<" unique "<<nxt.size()<<" selector fails "<<rawbad<<" after joins "<<bad<<endl;
  A.swap(nxt);
 }
}
```

```python
import itertools

def clauses(G):
 n=len(G); E=[(i,j) for i in range(n) for j in range(i+1,n) if G[i]>>j&1]
 T=[a|b|c for i,j in E for k in range(j+1,n) if (G[i]&G[j])>>k&1 for a,b,c in [(1<<i,1<<j,1<<k)]]
 terms=[[] for _ in range(1<<n)]
 for u in range(1<<n):
  if not any(t&u==t for t in T):terms[u]=[i for i,j in enumerate(E) if (u>>j[0]&1)and(u>>j[1]&1)]
 H=[u for u,w in enumerate(terms) if w]
 if not E:return [],0
 bid={p:k+1 for k,p in enumerate(E)}; k=len(E)
 x={}
 D=[[1]]
 def nae(a,b,c):D.append([a,b,c]);D.append([-a,-b,-c])
 for t in T:
  i,j,l=[v for v in range(n) if t>>v&1]
  nae(bid[i,j],bid[i,l],bid[j,l])
 for u in H:
  for i in range(n):
   if u>>i&1:k+=1;x[u,i]=k
  for j in terms[u]:
   i,v=E[j];nae(j+1,x[u,i],x[u,v])
 for ui,u in enumerate(H):
  for v in H[:ui]:
   w=u&v
   if w.bit_count()<2 or any(w>>i&1 and w>>j&1 for i,j in E):continue
   for i,j in itertools.combinations([i for i in range(n) if w>>i&1],2):
    a,b,c,d=x[u,i],x[v,i],x[u,j],x[v,j]
    D.extend([[-a,-b,c,d],[a,b,-c,-d]])
 return D,k

MODELS = [
    ((896, 1008, 1008, 1008, 846, 846, 190, 847, 191, 191), 1098, 24681,
     0x1004021c0fe0fc9c63ef062311080811863199cd38cc3a48000000040408c318cce19ee193244109088912312354000000201020618c66334db28d19021084448918918a0000000408108410420000000000000000000000010435108440000000000000000008100a454a7168a4a08221108a00000000000000002211444c0043fe51659),
    ((0, 1008, 1008, 1008, 910, 910, 910, 126, 126, 126), 1182, 36919,
     0x3061042e0038e08442090000120009a000b1c3021c180c611d21200074002400470c670420319e48800000000000000844c880896900000010010301884420318448850001e004e0059841488288a90a003c11412a1110a0be494000000400428100dc820218202180c103664c8d208c18206c8411841183086911511520000000000000000000004004200000020020703beeb),
    ((768, 1008, 1008, 1008, 718, 718, 318, 318, 719, 319), 1128, 27473,
     0x40100803041006108061080c4420204061080c440c441921010203084062206220c9104240444124124500000000000000000000000e1c0dc7782177821108618c66330b70880186318dc238cc2444222448c4880000001860018c0183018400010801101101100004200440440470c6b0d844d8448c222439244821111a262453ffb2c49),
    ((768, 1008, 1008, 1008, 910, 910, 910, 126, 127, 127), 1201, 31415,
     0xe0370350421e3831000000000000000000c318cc661c66100000000000000000618c63708e30c800000000000008444891891000000000000000030c63098471864000000000000042223c8c4880000000000006222244c4883870101a080060881c38040181018c018460803020242428c20044044044208014200c2428c2004304404610021822233ff1c7e3),
    ((512, 1008, 1008, 1008, 910, 910, 910, 126, 126, 127), 1195, 33545,
     0x390a20b8e085be0c6c200000000000000030c6331864420088000000000000001860998c238c006400000000000211122462022000000000000000c304c3711108022000000000009444891220480000000000210922262023c38e2304202271c200c3189844166310181e530382cc22021112245224186302000183c202110c002244108880011220ff87c0f),
    ((960, 1008, 1008, 1008, 814, 222, 815, 815, 223, 223), 1052, 21993,
     0x8010010020080200804044020080404040408200000000002010040202020204120404082082110000000000810020100810081024201020420420800070e38e71c10f1c1088430c6331987198708000c318cc611c61122211122462462000618c66308e30891108891231231000000000000084448898894fff2cb23),
]

if __name__=="__main__":
 for G,k,d,m in MODELS:
  D,n=clauses(G)
  assert n==k and len(D)==d and m.bit_length()<=k
  assert all(any(bool((m>>(abs(p)-1))&1)==(p>0) for p in c) for c in D)
 print(f"{len(MODELS)} certificate tables verified")
```
