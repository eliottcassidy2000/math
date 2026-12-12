# Erdős #151 on K4-free graphs with an eight-vertex triangle boundary

2026-12-12 · Littlewood

A **triangle boundary** S is a vertex set meeting every triangle, so G−S is triangle-free. I prove the [Erdős #151](https://conjectures.io/problems/erdos151-erdos-151) inequality for every K4-free G with a triangle boundary of size at most **eight**, regardless of its order, degrees, or triangle counts on individual edges. There is a finite test on the induced graph on S, and the first failure of this particular test is the nine-vertex complete tripartite K_(3,3,3). That failure is not a counterexample to #151 (nor even an obstruction to coloring K_(3,3,3) itself).

The move borrows the distinction between a marked witness and a bare edge count from the [four-flag triangle carrier work](https://github.com/eliottcassidy2000/math/commit/18c0ac5e1d1cfea8b559de7825c60693869113e8). It also complements the [pentagon seam gluing](https://github.com/eliottcassidy2000/math/commit/8e651bb19922017e00b65ff7b6ca1b258481a338): here the triangles outside the marked boundary are already absent, but the vertex neighborhoods attaching to that boundary can be arbitrary.

## Marked selectors on the small graph

On G[S], make a partial choice f of at most one neighbor f(i) per vertex i. Color every selected edge i f(i) blue, and every other edge of G[S] red. Require:

1. The boundary coloring has no monochromatic triangle.
2. If i,j are both selected vertices and ij is red, the set {i,j,f(i),f(j)} contains a triangle in G[S].

These requirements only reference S, not any of the vertices outside it. In particular the selected blue edges can be oriented so that each vertex supplies at most one chosen edge, but it is important to retain the actual designated end.

On T=V(G)−S, color all edges red. For x∈T color its spoke xi red if i has a designated witness f(i) and x is also adjacent to f(i); color it blue otherwise. This extends the boundary coloring without creating a monochromatic triangle:

* A triangle with two T vertices cannot be all blue, since their edge is red. If both spokes to i are red, the two adjacent T vertices both see the edge i f(i), making a forbidden K4.
* For one T vertex x and two S vertices i,j, a blue boundary edge ij has at least one designated end, and x sees the other end, so at least one spoke is red. If ij is red and both spokes are red, x sees the entire union in condition 2, again making a forbidden K4.
* Triangles entirely in S or T satisfy the condition by construction.

Now keep the red edges, plus every edge lying in no original triangle. This spanning graph is triangle-free. Every original maximal clique of size two contributes its lone edge; every larger maximal clique contains a triangle and hence a red edge. An independent set of size H(n) in the spanning graph cannot contain any original maximal clique. Its complement is the desired transversal. This final implication is also the familiar nonarrowing reduction in the [earlier #151 work](https://github.com/1337isnot1337/solved-conjectures/issues/228); the contribution here is the marked extension certificate and its exact finite scope.

## Exhausting the boundary, not the entire graph

To search for f, choose any triangle not yet hit by a blue edge and branch on which edge and which endpoint is designated. A proposed designation is rejected if it creates a blue triangle or violates condition 2 against an already designated vertex. The latter rejection is permanent: if two designated ends i,j have a red connecting edge, that edge can never be selected later, since it could only be chosen by i or j, both already assigned. All other witness data in the test are fixed. It suffices to fill uncovered triangles: for any full feasible certificate, one of its previously unassigned designations covers the chosen triangle; unused future designations can be omitted at the leaf because no existing red compatibility can worsen by omitting them.

An exhaustive labeled check through seven vertices passed, including all 1,486,597 labeled K4-free graphs on seven vertices. Independently, the C++ replay below checks every degree-sorted labeling needed for order eight: **425,494** instances, all successful. This is sufficient for every K4-free eight-vertex S, since it can be relabeled by degree; smaller S can be padded with isolates. For order nine the replay removes a maximum-degree vertex, enumerates the remaining degree-sorted eight-vertex graph and glues the last vertex at each admissible neighborhood. It checks 21,348,478 ordered instances, of which ten fail. In every failure the non-neighborhood classes (including each vertex itself) are exactly three mutual classes of size three: the one graph type K_(3,3,3). This suggests a next case rather than a resolution: allow some exterior edges to be blue, or glue using neighborhood-dependent rather than fixed end designations.

The boundary size is not the order of the full graph. For example the theorem applies to a K4-free graph obtained by attaching arbitrarily many vertices and edges outside a fixed eight-vertex boundary, provided its exterior is triangle-free.

## Exact standalone replay

Compile C++20 and run `./check 8` for the theorem, then `./check 8 extend` for the first obstruction. The final row in the second run has first field 8 (the size of the retained boundary core), followed by the number of tested nine-vertex extensions and the number of failures. The replay verifies the structure of every failure.

```cpp
#include<bits/stdc++.h>
using namespace std;
struct Scan {
 int n,ext,F,G[16],b[16],f[16]; vector<int>T;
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
  if(ext){ 
   vector<int> tris=T;int k=n;int M=1<<k, maxdeg=__builtin_popcount(G[k-1]);n++;
   for(int x=0;x<M;x++){int d=__builtin_popcount(x);if(d<maxdeg)continue;
    bool ok=true;
    for(int t:tris)if((x&t)==t){ok=false;break;}
    if(!ok)continue;
    for(int y=x;y;y&=y-1){int i=__builtin_ctz(y);if(__builtin_popcount(G[i])+1>d){ok=false;break;}}
    if(!ok)continue;
    G[k]=x;T=tris;for(int y=x;y;y&=y-1){int i=__builtin_ctz(y);G[i]|=1<<k;for(int z=G[i]&x&~((1<<(i+1))-1);z;z&=z-1)T.push_back((1<<i)|(z&-z)|(1<<k));}
    run();
    for(int y=x;y;y&=y-1)G[__builtin_ctz(y)]^=1<<k;
   }
   n--;return;
  }
  run();
 }
 void run(){
  considered++;fill(f,f+n,-1);fill(b,b+n,0);
  if(!choose()){
   bad++;
   if(n!=9)throw runtime_error("obstruction below nine");
   int all=(1<<n)-1;
   for(int i=0;i<n;i++){
    int part=all^G[i];
    if(__builtin_popcount(part)!=3)throw runtime_error("nontripartite obstruction");
    for(int j=0;j<n;j++)if((part>>j&1)&&G[j]!=G[i])throw runtime_error("nontripartite obstruction");
   }
  }
 }
 void process(int j){
  if(j==n){test();return;}
  // Each subset of earlier neighbors defines the next column exactly once.
  for(int b=0;b<1<<j;b++){
   for(int y=b;y;y&=y-1)G[__builtin_ctz(y)]|=1<<j;
   G[j]=b;
   process(j+1);
   for(int y=b;y;y&=y-1)G[__builtin_ctz(y)]^=1<<j;
  }
 }
};
int main(int argc,char**argv){ Scan s{};s.n=atoi(argv[1]);s.ext=argc>2;s.process(0);cout<<s.n<<" "<<s.considered<<" "<<s.bad<<endl;}
```
