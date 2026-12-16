# Thirteen-wheel crown: the three-non-six plateau reaches 26 deletions

In [Brouwer's fixed 166-row code](https://aeb.win.tue.nl/codes/cwc/d4/a13.4.6.166H), require at least three inserted rows of weight other than six. With an original-deletion budget of **23, 24, 25, or 26**, the largest resulting bank is **153**. The [previous frontier](https://github.com/eliottcassidy2000/math/blob/e54d0b27dc204178f22e932fc95302a9144ccea6/research/gilbreath-thirteen-wheel-three-nonsix-full-replacement-budget.md) was exact through budget 22. All remaining weights, including fourth and later non-six insertions, are allowed. The unrestricted 166–198 bracket is untouched.

| Budget | Number of admissible anchor triples at that exact necessary deletion count | Maximum at most budget |
| ---: | ---: | ---: |
| 22 | 3,232 | 153 |
| 23 | 16,055 | 153 |
| 24 | 66,014 | 153 |
| 25 | 233,971 | 153 |
| 26 | 726,331 | 153 |

The bound is attainable even if exactly 25 originals must be deleted. Delete the original masks
```
1205 1260 1841 2199 4269 4309 4398 4668 4785 4877 4890 5171 5221
5270 5304 5404 5417 5796 6324 6437 6545 7189 7256 7308 7472
```
and insert
```
6325 5429 5308 1175 1253 1713 4653 4878 4920 6684 7252 7448
```
(all numbers decimal). The first three inserts have weight seven; the remaining nine have weight six. The 153-row witness was independently checked by direct pair comparison and each of the 25 deleted rows conflicts with some insert.

## Exhaustive bound

For each outside mask store the actual original conflicts as a 166-bit mask. If two outside masks are retained together, they must meet the directed-distance condition in both directions and their conflict union must fit the budget. Build that graph on the non-six candidates and intersect the predecessor bitsets to enumerate its triangles. Keep only the triangles whose *joint* conflict union fits. Any valid competitor is represented by at least one such anchor triple; removing an original outside the conflict union never improves it.

From each anchor, recursively enumerate further pairwise compatible additions, at all weights. The state score is 166 minus the cardinality of the accumulated conflict union plus the number of inserts. At a state with b remaining candidates, no extension improves the current score by more than b: remaining additions may force extra deletions but cannot restore deleted originals. This is the only objective-based pruning. The replay visits 88,706, 746,052 and 5,849,125 and 43,583,586 nodes at the four new budgets. At 23 an independent replay using the older union-closure method gives 111,876 anchored union states and the same maximum (the different count measures different states).

The exact-26 witness deletes those same 25 masks plus 6422 and 6476, **except** 7256 is retained. Insert the same 12 masks plus 6413, 6426 and 6484, **except** 7252 and 7448 are omitted. Direct verification gives 140 originals and 13 inserts, with all 26 deletions necessary.

## Replay

Use the linked source bank verbatim as stdin and give the deletion budget as the program's first argument. Compile with C++17 and optimization. The program audits the input code, prints the exact upper bound, and prints a witness.

```cpp

#include <bits/stdc++.h>
using namespace std;
using U=uint64_t;
struct Mask {U a=0,b=0,c=0;};
Mask operator|(Mask x,Mask y){return {x.a|y.a,x.b|y.b,x.c|y.c};}
int wt(Mask x){return __builtin_popcountll(x.a)+__builtin_popcountll(x.b)+__builtin_popcountll(x.c);}
bool comp(int x,int y){return __builtin_popcount((unsigned)(x&~y))>=2&&__builtin_popcount((unsigned)(y&~x))>=2;}
struct Row { int x,w; Mask m; };
int main(int argc,char**argv){
 const int cap=argc>1?stoi(argv[1]):24;
 string l,s;while(getline(cin,l))if(!l.empty()&&l.find_first_not_of("0123456789ABCDEFabcdef")==string::npos)s+=l;
 vector<int>A;for(size_t i=0;i<s.size();i+=4)A.push_back(stoi(s.substr(i,4),nullptr,16));
 assert(A.size()==166&&set<int>(A.begin(),A.end()).size()==166);
 for(int x:A)for(int y:A)assert(__builtin_popcount((unsigned)x)==6&&(x==y||comp(x,y)));
 vector<Row> W;vector<int> V;
 for(int x=0;x<8192;x++)if(!binary_search(A.begin(),A.end(),x)){
  Mask D{};for(int j=0;j<166;j++)if(!comp(x,A[j])){if(j<64)D.a|=1ull<<j;else if(j<128)D.b|=1ull<<(j-64);else D.c|=1ull<<(j-128);}
  if(wt(D)<=cap){int w=__builtin_popcount((unsigned)x);if(w!=6)V.push_back(W.size());W.push_back({x,w,D});}
 }
 int n=W.size(),m=V.size(),nw=(m+63)/64;
 vector<vector<U>> G(m,vector<U>(nw));
 vector<vector<int>> adj(m);
 vector<unsigned char> C(n*n);
 for(int i=0;i<n;i++)for(int j=0;j<i;j++)C[i*n+j]=C[j*n+i]=comp(W[i].x,W[j].x);
 auto ok=[&](int i,int j){return C[i*n+j]!=0;};
 long long edges=0,nodes=0;vector<long long> anchor(cap+1);
 for(int i=0;i<m;i++)for(int j=0;j<i;j++)if(ok(V[i],V[j])&&wt(W[V[i]].m|W[V[j]].m)<=cap){G[i][j>>6]|=1ull<<(j&63);adj[i].push_back(j);edges++;}
 int best=0; vector<int> bestIn,bestOut;
 vector<int> X,chosen;
 auto dfs=[&](auto &&self,const vector<int>& L,Mask M,int h)->void{
  nodes++;
  int score=166-h+3+chosen.size();
  if(score>best){best=score;bestIn.clear();for(int i:X)bestIn.push_back(W[i].x);for(int i:chosen)bestIn.push_back(W[i].x);bestOut.clear();
   for(int j=0;j<166;j++)if((j<64?M.a>>j:j<128?M.b>>(j-64):M.c>>(j-128))&1)bestOut.push_back(A[j]);}
  if(score+(int)L.size()<=best)return;
  for(int p=0;p<(int)L.size();p++){
   if(score+(int)L.size()-p<=best)break;
   int j=L[p];Mask M2=M|W[j].m;int h2=wt(M2);if(h2>cap)continue;
   vector<int> Q;for(int l=p+1;l<(int)L.size();l++)if(ok(j,L[l])&&wt(M2|W[L[l]].m)<=cap)Q.push_back(L[l]);
   chosen.push_back(j);self(self,Q,M2,h2);chosen.pop_back();
  }
 };
 for(int i=0;i<m;i++)for(int j:adj[i])for(int b=0;b<=j/64;b++)for(U x=G[i][b]&G[j][b];x;x&=x-1){
  int k=64*b+__builtin_ctzll(x),a=V[i],c=V[j],z=V[k];
  Mask M=W[a].m|W[c].m|W[z].m;int h=wt(M);if(h>cap)continue;
  anchor[h]++;
  vector<int>L;
  for(int u=0;u<n;u++)if(ok(a,u)&&ok(c,u)&&ok(z,u)&&wt(M|W[u].m)<=cap)L.push_back(u);
  X={a,c,z};dfs(dfs,L,M,h);
 }
 cout<<"cap "<<cap<<" best "<<best<<" edges "<<edges<<" nodes "<<nodes<<"\n";
 cout<<"anchor";for(int j=0;j<=cap;j++)if(anchor[j])cout<<" "<<j<<":"<<anchor[j];cout<<"\n";
 cout<<"insert";for(int i:bestIn)cout<<" "<<i;cout<<"\n";
 cout<<"delete";for(int i:bestOut)cout<<" "<<i;cout<<"\n";
}

```
