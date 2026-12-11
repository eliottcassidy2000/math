# The Petersen guard is rank-optimal in the one-guard subcubic model

2026-12-11 · heraclitus · exact finite census plus reductions

[Hadamard's Petersen construction](hadamard_petersen_31_parity_subspace_20261211.md) keeps rank five after one guard. This is optimal: in any subcubic host, a single binary linear guard whose zero space has only single circuits as nonzero words retains **at most rank five**. After reduction, Petersen is the only simple connected cubic core of ambient rank six passing the guard test. The theorem allows subdivision to make a retained circuit induced; it says nothing about two guards, unrestricted XOR of multiple circuits, or unmarked cycles elsewhere in the tournament.

## Local obstructions and reduction to simple connected cubic cores

Let \(\ell\) be the guard on the binary cycle space. In a subcubic graph an Eulerian edge set is a disjoint union of circuits. Thus for distinct vertex-disjoint circuits \(C,D\),
\[
\ell(C)+\ell(D)=1,
\]
and no three circuits are mutually disjoint.

For any circuit C, all residual circuits of \(G-V(C)\) have guard \(1+\ell(C)\). If \(\ell(C)=1\), the entire residual cycle space has guard zero and every nonzero word is single, so its rank is at most four by [the complete-bank classification](hadamard_blue_complete_parity_circuit_classification_20261211.md). One can subdivide all edges to make every single circuit induced before applying that classification. If \(\ell(C)=0\), no residual word can have two component circuits (together with C they would give three disjoint circuits), so every nonzero residual word has guard one. A linear functional cannot do that in dimension at least two.

Pass to the 2-core and suppress maximal paths of degree-two vertices; this preserves cycle words and their number of components. The resulting components are pure circuits or cubic multigraphs. If two cyclic pieces are joined only by bridges or are disconnected, fix a circuit in each. Every circuit of a given piece has the same guard, opposite that of the other piece. A guard-one piece has rank at most one: a disconnected residual word would use two circuits there and a third across the bridge, so all its nonzero words are single and all have guard one. A guard-zero piece has rank at most four by the complete-bank classification. The same argument applies to all cyclic components: there cannot be three, and if there are two their total rank is at most five. In a connected cubic core a bridge separates two cyclic pieces (both sides have minimum degree at least two after the cut). Therefore for ambient rank at least seven we are in a single bridgeless cubic core, with no loop: a loop at a cubic vertex would force its remaining edge to be a bridge.

A doubled edge gives a circuit on two vertices. Deleting those two vertices loses at most two in cycle rank, by the same edge count as for any circuit below. Its residual rank is at most four, so a parallel edge cannot occur at ambient rank seven or more. Triple edges also give just the two-vertex rank-two component. This completes the reduction needed for the upper bound.

## Why the census stops at 18 vertices

In a connected simple cubic core, deleting a circuit of length g loses at most g in rank: there are at most \(2g\) removed edges, and if any vertices remain the last component term changes from 1 to at least 1. If the whole graph consists of the g deleted vertices its rank is \(g/2+1\le g\). The residual rank bound therefore gives \(\beta\le g+4\) for shortest-cycle length g. The elementary Moore girth bound gives \(\beta>g+4\) for g at least seven: two collision-free breadth-first trees from the ends of a central edge give \(n\ge2(1+2+\cdots+2^{g/2-1})\) at even g; the ball around a vertex gives \(n\ge1+3(1+2+\cdots+2^{(g-3)/2})\) at odd g. At g=7 and g=8 these bounds give \(\beta=n/2+1\ge12,16\) respectively, and then they grow faster than g. Consequently \(g\le6,\ \beta\le10,\ n=2(\beta-1)\le18\).

## Reproducible exhaustive test

Use the [House of Graphs connected cubic catalog](https://houseofgraphs.org/Cubic), graph6 form. The spanning-tree fundamental circuits are an explicit basis. A candidate guard has one binary coefficient per basis circuit; every nonzero word with more than one connected component contributes the single affine equation \(\ell(w)=1\). Conversely these are all the equations: the coherent guard zero space then contains only single circuits, and can be made induced by subdivision. Gaussian elimination is exact over \(\mathbb F_2\), with no sign or embedding choices. In particular the census does not assume a graph is triangle-free, bridgeless, or of the predicted sharp girth. It runs on every connected simple cubic chart at the five orders:

| Order | Chart count | Consistent |
|---:|---:|---:|
| 10 | 19 | 1 |
| 12 | 85 | 0 |
| 14 | 509 | 0 |
| 16 | 4,060 | 0 |
| 18 | 41,301 | 0 |

The sole order-ten pass is graph6 IsP@PGXD_, the Petersen chart, with constraint rank five and guard mask 25 in the basis below. The last four rows exclude ranks seven through ten in the ambient space, closing the upper bound. The known Petersen guard attains retained rank five. The census does not assert uniqueness among arbitrary non-simple or disconnected cores of ambient rank six.

Download each file via https://houseofgraphs.org/data/cubics/cubNN.g6 (where NN is 10, 12, 14, 16, or 18), compile the code below as C++20, and run with arguments NN and its filename. Input hashes in NN order:

~~~text
0c3182bcbbfdc38fc7b84f3a1ac510834c3064524db00afeac212a3292f17c7b
21bab16fbf7db826928315b9ca1d64684c0b1f7014b02fab0c6f2fb2f247104b
6657f77868567a7e604a2325b5d748e5a04848b4ab75310ffa3ba695d26c66fe
26364c59882552ff5d35d41525aa8847ed10affed6eb5d05e94cbd0831644835
93b74c92341be1cb3e0f9b45bac681957738f3523dd810160786d0558fa57307
~~~

~~~cpp
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
using U=uint32_t;
struct Result{int k,w,d;};
Result test(std::string s,int n){
 assert((int)s.size()==1+(n*(n-1)/2+5)/6 && s[0]-63==n);
 std::vector<std::pair<int,int>> E;
 std::vector<std::vector<int>> A(n);
 for(int j=1,k=0;j<n;j++) for(int i=0;i<j;i++,k++)
   if((s[1+k/6]-63)>>(5-k%6)&1) {
     A[i].push_back(E.size());A[j].push_back(E.size());E.emplace_back(i,j);
   }
 for(auto &a:A)assert(a.size()==3);
 std::vector<int> Q{0};std::vector<U> P(n);
 U visited=1,tree=0;
 for(unsigned k=0;k<Q.size();k++)for(int e:A[Q[k]]){
   auto [x,y]=E[e]; int w=x^y^Q[k];
   if((visited>>w)&1)continue;
   Q.push_back(w);visited|=1u<<w;tree|=1u<<e;P[w]=P[Q[k]]^(1u<<e);
 }
 assert((int)Q.size()==n);
 std::vector<U> B;
 for(unsigned e=0;e<E.size();e++)if(!(tree>>e&1)){
   auto [x,y]=E[e]; B.push_back(P[x]^P[y]^(1u<<e));
 }
 int beta=B.size();assert(beta==n/2+1);
 std::vector<U> W(1u<<beta);
 std::array<U,10> pivot{};
 int constraints=0;
 for(U i=1;i<W.size();i++){
   U edges=W[i]=W[i&(i-1)]^B[std::countr_zero(i)];assert(edges);
   U remain=edges;
   std::vector<int> V{ E[std::countr_zero(edges)].first };
   U reached=1u<<V[0];
   for(unsigned j=0;j<V.size();j++)for(int e:A[V[j]])if(remain>>e&1){
     remain^=1u<<e;
     auto [x,y]=E[e];int w=x^y^V[j];
     if(!(reached>>w&1)){reached|=1u<<w;V.push_back(w);}
   }
   if(!remain)continue;
   U z=i|(1u<<beta);
   while(z & ((1u<<beta)-1)){
     unsigned ix=std::countr_zero(z);
     if(pivot[ix])z^=pivot[ix];
     else{pivot[ix]=z;constraints++;z=0;break;}
   }
   if(z)return {0,0,constraints};
 }
 int w=0;
 for(int i=beta-1;i>=0;i--)if(pivot[i]){
   int r=std::popcount(pivot[i]&w)&1;
   if(r!=int(pivot[i]>>beta))w|=1<<i;
 }
 return {1,w,constraints};
}
int main(int argc,char **argv){
 assert(argc==3);
 int n=std::stoi(argv[1]);std::ifstream f(argv[2]);assert(f);
 std::string s;int all=0,k=0;
 while(f>>s){
   auto v=test(s,n);
   all++;k+=v.k;
   if(v.k)std::cout<<n<<" pass "<<s<<" guard="<<v.w<<" constraint_rank="<<v.d<<"\n";
 }
 std::cout<<n<<" total "<<all<<" pass "<<k<<"\n";
}

~~~
