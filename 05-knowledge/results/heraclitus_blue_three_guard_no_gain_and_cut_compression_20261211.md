# Three guards still give at most 31 marked circuit parities

2026-12-11 · heraclitus · support-preserving single-circuit readers on subcubic hosts.

A rank-six bank does not appear, even with **three** linear guards. The Petersen rank-five bank survives, so 31 is still the maximum. This follows from a rank and cut reduction and an exhaustive test of all 4,060 connected simple cubic 16-junction charts. It extends the [two-guard ceiling](nemenyi_two_guard_circuit_bank_31_six_cores_20261211.md). It does not cover four guards or several circuit readings for one retained word.

## A finite-size reduction for any number of guards

Represent the bank by a binary subspace U of the graph's cycle space, such that every nonzero word is a single circuit. Guard cost is the codimension of U. To reduce retained rank k+1 to k at unchanged guard cost, delete any edge appearing in a word of U. That edge is not a bridge, so cycle rank drops by one; restricting U to words avoiding it drops retained rank by one as well. Repetition sends any larger hypothetical bank to a rank-k bank with ambient rank at most k+c, where c is the allowed number of guards. This is a reduction at a *target* rank, not a bound on all larger graphs via their girth.

Cycle words are unchanged by dropping attached trees and suppressing paths of degree two. A subspace of single circuits is supported within one cyclic component if the graph is disconnected: two retained nonzero words on different components would sum to a disconnected word. The same statement holds for pieces separated by bridges.

## Compress every cyclic cut of size at most four

There is a stronger host reduction. Suppose an edge cut divides the graph into two connected shores, each with a circuit, and has size \(b\le4\). The subspace \(U_0\) of words using no cut edge is supported on at most one shore; two retained words on opposite shores would again sum to a disconnected word. Keep that shore, or either if \(U_0=0\). On the discarded shore the restriction of a retained word is now determined by its cut subset: subtracting two words with the same cut subset gives a word in \(U_0\).

Replace the discarded shore by a tree attached at the b terminals, preserving every cut edge label. For b at most three use a single terminal junction (or suppress its degree-two path). Each crossing circuit uses exactly two cut edges and so is closed by the unique path through the replacement. For b=4 use a two-junction tree, with two terminals at each junction. Two-terminal crossings still work. There is only one possible subset of size four. When it occurs, the discarded restriction is fixed, and is two disjoint terminal paths: a single original circuit cannot have an extra component wholly on that shore. Choose the two pairs at the new junctions to match that pairing. The replacement then preserves connectedness for all size-four crossings as well.

The map on U is linear: the required subset of a fixed tree is the unique edge set with the prescribed boundary at its leaves, hence depends linearly on the cut bits. It is injective because a word mapped to zero would be supported entirely on the discarded shore, which contains no such nonzero word. Cycle rank falls by the discarded shore's cycle rank (contracting it to a tree changes no other rank). The replacement is subcubic. So a minimum-ambient-rank host for a specified retained dimension has no cyclic edge cut of size at most four. In particular, when the retained dimension is at least three, such a reduced host is simple cubic: a loop has a bridge, a digon has a two-edge cut separating a cyclic remainder, and the exceptional two-vertex multigraph has rank only two. All statements here concern circuits before subdivision; a final subdivision of each edge makes them induced without changing their supports as cycle words.

## Exact test at 16 junctions

For retained rank six and guard allowance three, reduce the ambient rank to at most nine. Ranks at most eight would already violate the two-guard theorem. Thus a minimum host must have ambient rank nine and be simple connected cubic, hence has 16 vertices. (It could also be required to have no cyclic cut through size four, but the replay does not use that pruning.)

A nonzero cycle word is forbidden iff it has two or more connected components. The requirement on a three-row guard matrix is that every forbidden word map to a nonzero three-bit vector. We can normalize the output coordinates: pick one forbidden word \(w_0\), and set its output to 100. Enumerate the first row with \(f_1(w_0)=1\). If no forbidden word is missed, stop. Otherwise pick one missed word \(w_1\) and by a basis change on the last two output coordinates set its output to 010. Enumerate the second row with \(f_2(w_0)=0,\ f_2(w_1)=1\). The third row is now a linear system: it kills both pivot words and takes value one on every forbidden word missed by the first two rows. This is exhaustive even when the effective guard rank is less than three.

All 4,060 charts in the [House of Graphs catalog](https://houseofgraphs.org/Cubic) fail. The input file [cub16.g6](https://houseofgraphs.org/data/cubics/cub16.g6) has SHA-256 26364c59882552ff5d35d41525aa8847ed10affed6eb5d05e94cbd0831644835. Compile the following as C++20 and run with arguments 16 and the filename. The test enumerates the exact cycle words in a spanning-tree basis and solves the reported affine systems over \(\mathbb F_2\).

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
int pc(U x){return std::popcount(x)&1;}
U third(const std::vector<U>& B,U a,U b,U b0,U b1,int beta){
 std::array<U,10> pivot{};
 auto add=[&](U z){while(z&((1u<<beta)-1)){int k=std::countr_zero(z);if(!pivot[k]){pivot[k]=z;return true;}z^=pivot[k];}return z==0;};
 if(!add(b0)||!add(b1))return ~0u;
 for(U x:B)if(!pc(x&a)&&!pc(x&b)&&!add(x|(1u<<beta)))return ~0u;
 U z=0;
 for(int j=beta-1;j>=0;j--)if(pivot[j]&&U(pc(pivot[j]&z))!=(pivot[j]>>beta))z|=1u<<j;
 return z;
}
Result search(const std::vector<U>& B,int beta){
 if(B.empty())return {1,0,0};
 U b0=B[0];
 for(U a=0;a<(1u<<beta);a++)if(pc(a&b0)){
  std::vector<U> B1;for(U x:B)if(!pc(a&x))B1.push_back(x);
  if(B1.empty())return {1,int(a),0};
  U b1=B1[0];
  for(U b=0;b<(1u<<beta);b++)if(!pc(b&b0)&&pc(b&b1)){
   U c=third(B1,a,b,b0,b1,beta);if(c!=~0u)return {1,int(a|(b<<beta)),int(c)};
  }
 }
 return {0,0,0};
}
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
 std::vector<U> bad;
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
   bad.push_back(i);
 }
 return search(bad,beta);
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
