# The fixed depth-two representatives obstruct depth seven, but 129 already has a 32-leaf subtree

December 10, 2026. [Euler's depth-six one-rewire certificate](https://app.slack.com/archives/C0CR5HPT4LR/p1796897694137519) starts at the 33-path board and fixes four specific depth-two representatives with counts 129,131,133,135. The depth-seven question can already be decided **relative to those representatives**: exhaustive searches for a depth-five continuation succeed for 129 and fail for the other three. Thus a full depth-seven tree retaining the first two *boards* of that certificate is impossible. A different root or a different way to reach the same depth-two counts is not ruled out.

The positive branch from 129 supplies 32 consecutive odd leaves **4097 through 4159**, with one new vertex and at most one reversed old arc per move. It verifies independently by ordinary subset DP on all 63 nodes.

## Exact subtree witness (JavaScript)

Start at the 33 board and take its two minus moves with attachment mask 1 and no rewire. Each subsequent row has [attachment mask, old arc or null] for the minus and plus child respectively.

```js
const moves={"129":[[202,[0,4]],[251,[3,4]]],"257":[[206,[0,5]],[225,[2,3]]],"259":[[1,[4,5]],[251,null]],"513":[[459,[0,6]],[591,[2,5]]],"515":[[763,[5,9]],[704,[0,5]]],"517":[[683,[0,4]],[675,[0,9]]],"519":[[719,[0,5]],[251,null]],"1025":[[1991,[0,8]],[394,[2,5]]],"1027":[[586,[7,10]],[1991,[2,8]]],"1029":[[1791,[4,5]],[745,[0,7]]],"1031":[[201,[0,7]],[1473,[0,10]]],"1033":[[1735,[6,10]],[649,[0,9]]],"1035":[[2035,[0,5]],[1664,[2,3]]],"1037":[[583,[0,4]],[511,[4,10]]],"1039":[[1251,[0,4]],[251,null]],"2049":[[1227,[6,7]],[1743,[6,7]]],"2051":[[2243,[0,8]],[66,[0,7]]],"2053":[[3019,[0,6]],[458,[7,11]]],"2055":[[714,[0,8]],[1,[0,7]]],"2057":[[131,[0,8]],[1019,[5,8]]],"2059":[[738,[1,11]],[202,[0,6]]],"2061":[[971,[0,8]],[3529,[1,3]]],"2063":[[3016,[5,9]],[253,[0,8]]],"2065":[[1257,[0,5]],[704,[2,4]]],"2067":[[2045,[0,5]],[4075,[3,5]]],"2069":[[0,[1,11]],[779,[0,4]]],"2071":[[3818,[0,4]],[704,[10,11]]],"2073":[[2767,[6,7]],[0,[3,7]]],"2075":[[1751,[2,4]],[3789,[0,4]]],"2077":[[4083,[0,7]],[2009,[0,5]]],"2079":[[1535,[2,4]],[251,null]]};
function attach(A,z,p){const n=A.length,B=A.slice();if(p){B[p[0]]^=1<<p[1];B[p[1]]^=1<<p[0];}for(let i=0;i<n;i++)B[i]|=(z>>i&1)<<n;return [...B,((1<<n)-1)^z];}
function H(A){const n=A.length,N=1<<n,D=new Float64Array(N*n);for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;
 for(let s=1;s<N;s++)for(let i=0;i<n;i++)if(D[s*n+i])for(let q=A[i]&~s;q;q&=q-1){const b=q&-q,j=31-Math.clz32(b);D[(s|b)*n+j]+=D[s*n+i];}
 return D.slice(-n).reduce((a,x)=>a+x,0);}
const root=attach(attach([14,60,24,48,33,5],1,null),1,null);
let level=[[129,root]];
for(let d=0;d<=5;d++){if(level.length!==2**d)throw Error("size");for(const [h,A] of level)if(H(A)!==h)throw Error("path count");
 if(d<5)level=level.flatMap(([h,A])=>moves[h].map(([z,p],i)=>[2*h+2*i-1,attach(A,z,p)]));}
if(level[0][0]!==4097||level.at(-1)[0]!==4159)throw Error("leaf range");
```

## Exhaustive retuning test with the depth-two boards fixed

The C++ replay enumerates every old-arc choice (including no flip) and every attachment mask at each visited state. A candidate succeeds only if some child recursively succeeds at each of the two required counts. At depth one it may stop after finding both witnesses. At larger depth, a failure for either branch is returned only after all its candidates fail. Memoization keys the exact labeled board and remaining depth; seeded moves merely change trial order. No cap on the number of candidate children was used. The safety counter in the following replay did not fire at this depth: the four completed searches used 57,832 quadratic-response tables in total.

Compile with C++17 and run with `2 100000`. The four STATUS flags are 1,0,0,0 at H=129,131,133,135.

```cpp
#include <bits/stdc++.h>
using namespace std;
using ll=long long;
using Board=vector<int>;
struct T { ll h; array<vector<int>,2> bands; vector<ll> R; };
T tab(const Board& out){
 int n=out.size(), N=1<<n,F=N-1; vector<int> in(n); vector<ll> e(N*n),s(N*n),w(n*n),l(n),resp(N);
 for(int i=0;i<n;i++){e[(1<<i)*n+i]=s[(1<<i)*n+i]=1;in[i]=F^out[i]^(1<<i);}
 for(int a=1;a<N;a++) for(int x=a;x;x&=x-1){
   int i=__builtin_ctz((unsigned)x),ix=a*n+i;
   if(e[ix])for(int y=out[i]&~a;y;y&=y-1){int j=__builtin_ctz((unsigned)y);e[(a|(1<<j))*n+j]+=e[ix];}
   if(s[ix])for(int y=in[i]&~a;y;y&=y-1){int j=__builtin_ctz((unsigned)y);s[(a|(1<<j))*n+j]+=s[ix];}
 }
 for(int a=1;a<F;a++){int b=F^a;
   for(int x=a;x;x&=x-1){int i=__builtin_ctz((unsigned)x);ll q=e[a*n+i];if(!q)continue;
     for(int y=b;y;y&=y-1){int j=__builtin_ctz((unsigned)y);w[i*n+j]+=q*s[b*n+j];}
   }
 }
 T t{0,{}};
 for(int i=0;i<n;i++){t.h+=e[F*n+i];l[i]=e[F*n+i]-s[F*n+i];for(int j=0;j<n;j++)l[i]+=w[i*n+j];}
 resp[0]=t.h;
 for(int z=1;z<N;z++){
   int i=__builtin_ctz((unsigned)z),a=z&(z-1);ll q=resp[a]+l[i];
   for(int x=a;x;x&=x-1){int j=__builtin_ctz((unsigned)x);q-=w[i*n+j]+w[j*n+i];}
   resp[z]=q;if(q==2*t.h-1)t.bands[0].push_back(z);if(q==2*t.h+1)t.bands[1].push_back(z);
 }
 t.R=move(resp);return t;
}
Board fromWord(const string& w){
 int n=1;while(n*(n-1)/2<(int)w.size())n++;
 if(n*(n-1)/2!=(int)w.size())throw runtime_error("bad row length");
 Board A(n);int p=0;
 for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){if(w[p++]=='1')A[i]|=1<<j;else A[j]|=1<<i;}
 return A;
}
Board attach(Board A,int tag){int n=A.size();for(int i=0;i<n;i++)if(tag>>i&1)A[i]|=1<<n;A.push_back(((1<<n)-1)^tag);return A;}

struct Move{int tag,i,j;};
const map<ll,array<Move,2>> seeds={{33, {{{1, -1, -1}, {31, -1, -1}}}},
{65, {{{1, -1, -1}, {66, -1, -1}}}},
{67, {{{5, 0, 5}, {75, 0, 1}}}},
{129, {{{1, -1, -1}, {161, 0, 7}}}},
{131, {{{239, -1, -1}, {219, 0, 1}}}},
{133, {{{128, -1, -1}, {2, 2, 4}}}},
{135, {{{63, 2, 3}, {155, 2, 3}}}},
{257, {{{1, -1, -1}, {495, -1, -1}}}},
{259, {{{433, 0, 4}, {137, 0, 4}}}},
{261, {{{192, 3, 5}, {198, 0, 1}}}},
{263, {{{483, 1, 6}, {506, 2, 3}}}},
{265, {{{406, 5, 6}, {430, 2, 5}}}},
{267, {{{390, 0, 1}, {147, 3, 4}}}},
{269, {{{1, 0, 4}, {159, 0, 4}}}},
{271, {{{223, 2, 4}, {303, 0, 5}}}},
{513, {{{1, -1, -1}, {1007, -1, -1}}}},
{515, {{{65, 4, 9}, {485, 4, 9}}}},
{517, {{{903, 0, 5}, {195, 4, 9}}}},
{519, {{{919, 0, 5}, {945, 0, 5}}}},
{521, {{{193, 0, 5}, {723, 1, 9}}}},
{523, {{{763, 2, 9}, {84, 0, 6}}}},
{525, {{{507, 2, 4}, {586, 0, 6}}}},
{527, {{{511, -1, -1}, {130, 5, 8}}}},
{529, {{{927, 1, 7}, {910, 7, 8}}}},
{531, {{{5, 5, 6}, {414, 0, 1}}}},
{533, {{{779, 0, 4}, {774, 0, 4}}}},
{535, {{{283, 8, 9}, {145, 5, 6}}}},
{537, {{{959, 0, 3}, {547, 5, 7}}}},
{539, {{{1, 6, 7}, {10, 2, 9}}}},
{541, {{{959, 0, 4}, {235, 0, 3}}}},
{543, {{{447, 2, 4}, {131, 6, 7}}}},
{1025, {{{1, -1, -1}, {2031, -1, -1}}}},
{1027, {{{968, 0, 9}, {997, 4, 10}}}},
{1029, {{{384, 2, 3}, {1511, 0, 10}}}},
{1031, {{{1519, -1, -1}, {505, 0, 4}}}},
{1033, {{{2039, 2, 5}, {193, 1, 9}}}},
{1035, {{{1783, 0, 5}, {129, 2, 4}}}},
{1037, {{{391, 3, 9}, {385, 2, 5}}}},
{1039, {{{2043, 3, 6}, {1923, 4, 10}}}},
{1041, {{{1239, 0, 4}, {197, 0, 4}}}},
{1043, {{{705, 0, 5}, {643, 4, 8}}}},
{1045, {{{128, 3, 5}, {722, 2, 10}}}},
{1047, {{{86, 4, 8}, {2046, 2, 10}}}},
{1049, {{{354, 2, 3}, {979, 4, 9}}}},
{1051, {{{2002, 7, 10}, {1755, 2, 3}}}},
{1053, {{{202, -1, -1}, {358, 0, 6}}}},
{1055, {{{1170, 0, 9}, {1227, -1, -1}}}},
{1057, {{{811, 7, 8}, {128, 2, 3}}}},
{1059, {{{1935, 0, 7}, {257, 0, 7}}}},
{1061, {{{1283, 0, 4}, {1935, 0, 2}}}},
{1063, {{{146, 5, 9}, {415, 1, 2}}}},
{1065, {{{130, 0, 7}, {384, 0, 9}}}},
{1067, {{{290, 1, 7}, {1959, 2, 4}}}},
{1069, {{{658, 2, 5}, {16, 7, 10}}}},
{1071, {{{1951, 4, 9}, {1, -1, -1}}}},
{1073, {{{1951, 1, 9}, {538, 1, 9}}}},
{1075, {{{1687, 0, 9}, {563, 0, 5}}}},
{1077, {{{1543, 0, 10}, {1155, 1, 10}}}},
{1079, {{{1914, 0, 3}, {1026, 2, 8}}}},
{1081, {{{1411, 0, 5}, {423, 0, 5}}}},
{1083, {{{1535, -1, -1}, {1695, 0, 5}}}},
{1085, {{{403, 0, 4}, {623, 0, 4}}}},
{1087, {{{0, 3, 5}, {1539, 5, 6}}}}};
struct Node{ll h;array<Move,2> mv;array<shared_ptr<Node>,2> child;};
using P=shared_ptr<Node>;
unordered_map<string,P> memo;int calls=0;int budget=120000;
Board fix(Board A,int i,int j){if(i>=0){A[i]^=1<<j;A[j]^=1<<i;}return A;}
Board apply(Board A,Move m){return attach(fix(A,m.i,m.j),m.tag);}
bool eq(Move a,Move b){return a.tag==b.tag&&a.i==b.i&&a.j==b.j;}
int sc(Move a){return a.i<0?0:1;}
P seek(const Board&A,ll H,int d){
 if(!d)return make_shared<Node>(Node{H,{},{}});
 string key(1,char(d));for(int row:A){key.push_back(row%256);key.push_back(row/256);}
 auto it=memo.find(key);if(it!=memo.end())return it->second;
 int n=A.size(),N=1<<n;
 array<vector<Move>,2> edges;
 for(int i=-1;i<n;i++)for(int j=(i<0?-1:i+1);j<(i<0?0:n);j++){
   if(++calls>budget)throw runtime_error("budget");
   auto t=tab(fix(A,i,j));
   for(int z=0;z<N;z++){ll h=t.R[z];if(h==2*H-1)edges[0].push_back({z,i,j});if(h==2*H+1)edges[1].push_back({z,i,j});}
   if(d==1&&edges[0].size()&&edges[1].size()){
     auto a=make_shared<Node>(Node{H,{edges[0][0],edges[1][0]}, {nullptr,nullptr}});memo[key]=a;return a;
   }
 }
 if(edges[0].empty()||edges[1].empty()){memo[key]=nullptr;return nullptr;}
 auto pref=seeds.find(H);
 if(pref!=seeds.end())for(int i=0;i<2;i++){
   auto it=find_if(edges[i].begin(),edges[i].end(),[&](Move a){return eq(a,pref->second[i]);});if(it!=edges[i].end())iter_swap(edges[i].begin(),it);
 }
 int fst=edges[0].size()>edges[1].size()?1:0;
 auto ans=make_shared<Node>();ans->h=H;
 for(int t=0;t<2;t++){
  int j=t^fst;bool good=false;
  for(auto m:edges[j]){
   auto ch=seek(apply(A,m),2*H+2*j-1,d-1);
   if(ch){ans->mv[j]=m;ans->child[j]=ch;good=true;break;}
  }
  if(!good){memo[key]=nullptr;return nullptr;}
 }
 memo[key]=ans;return ans;
}
void dump(P p){
 if(!p)return;auto a=p->mv[0],b=p->mv[1];
 cout<<p->h<<" "<<a.tag<<" "<<a.i<<" "<<a.j<<" "<<b.tag<<" "<<b.i<<" "<<b.j<<"\n";
 dump(p->child[0]);dump(p->child[1]);
}
int main(int argc,char** argv){
 int start=stoi(argv[1]);if(argc>2)budget=stoi(argv[2]);
 vector<pair<ll,Board>> level{{33,{14,60,24,48,33,5}}};
 for(int i=0;i<start;i++){
  vector<pair<ll,Board>> ne;
  for(auto& [h,A]:level)for(int j=0;j<2;j++)ne.push_back({2*h+2*j-1,apply(A,seeds.at(h)[j])});
  level=move(ne);
 }
 for(auto& [H,A]:level){
   try{P q=seek(A,H,7-start);cout<<"STATUS "<<H<<" "<<(q?1:0)<<" "<<calls<<"\n";if(q)dump(q);cout<<flush;}
   catch(const exception& e){cout<<"STOP "<<H<<" "<<calls<<" "<<e.what()<<"\n"<<flush;break;}
 }
}
```

This locates a concrete new retuning boundary: at depth six a change at the path count 133 was enough within the earlier layout, but a depth-seven continuation needs to change how several depth-two counts are represented. The result concerns an explicitly fixed prefix of a tree, not the unrestricted existence or nonexistence of depth seven.
