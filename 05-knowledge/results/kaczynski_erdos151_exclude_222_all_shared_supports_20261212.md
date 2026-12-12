# No 222-red palette on the connected 81-vertex Erdős #151 board

The physical minimum on the connected ternary board is now in **223–225**. The preceding [weighted exclusion](https://github.com/eliottcassidy2000/math/commit/f5e7f626a8bbdf1e5f59f28e11ef70b0732a3e30) proved that any 222-red palette would require at least five shared doubles. The exact same proof search finished the last two cases, five and six shared doubles, with no completion. Six is the absolute maximum at this budget: every one of the 216 pure lines needs at least one red, and every double adds one. Euler's periodic exclusion then implies that any 223- or 224-red palette, if it exists, has trivial translation stabilizer.

This is the original two-edge-coloring problem on all 648 physical edges and 864 triangles of the 81-vertex board, not a restriction to a marked tag, a plane quotient or to periodic palettes. It does not resolve unrestricted Erdős #151.

## Last two layers

Run the C++ replay below as `g++ -O3 -std=c++17 verify.cpp -o verify && ./verify 6 6 5`. It generates canonical prefixes as needed, skips already settled lower layers, and checks every remaining placement. Counts are cumulative for support trials and search nodes.

```
layer 5 canonical 87617 solved 87244 nodes 301691664 supports 2703203
layer 6 canonical 1484709 solved 1353254 nodes 478409368 supports 4056457
WEIGHTED EXCLUDED THROUGH 222 reds with at most 6 shared doubles; tested 1440498 nodes 478409368 supports 4056457
```

The final program summary alone is shorthand for combining this run with the earlier lower-layer replay. The arguments 6 6 0 check all layers in one run. Its counts before layer five will therefore differ.

## Why the pruning preserves all physical palettes

Each pure line is colored via a minority position and a double mark (the mark records whether red is the majority); no pure line can be monochromatic. Every physical triangle is covered by one of the 36 nine-site planes. Local tables retain the cheapest private completion for each exact shared six-line boundary, including the minority positions and double marks. Replacing a more expensive private completion by the cheapest identical boundary cannot create a contradiction elsewhere and may only help a ≤222 budget.

The 1,296 checked geometric symmetries act on physical lines. A lexicographically minimal shared set has canonical increasing prefixes: applying a symmetry that beats one prefix would beat the full set, since extra images can only make the first entries of the sorted list smaller. After choosing the shared marks, a private support is the set of planes with at least one private double. Clean obstruction windows must meet an actual marked register. Moving the check to private plane supports is exact for those windows: a private line is in a union of full plane windows exactly when its unique plane is in the union. It is used only to forbid impossible supports, not to certify colorability.

For each surviving shared/private placement, tables propagate allowed minority values and the sum of per-plane private lower bounds, then branch over a remaining shared minority value. The terminal reconstruction reads all 648 edge bits from mutually compatible planes and checks all 864 triangles; no terminal witness was found. The positive budget matters: private optimization is safe because the theorem excludes all palettes with *at most* 222 red edges.

## Replay

```cpp
#include <bits/stdc++.h>
using namespace std;
using Q=uint64_t;using Set=array<Q,4>;
struct Model{
 int n;vector<int>S;vector<vector<int>> add;vector<int>neg;vector<array<int,3>>L,T;vector<array<int,2>>at;
 int edge(int x,int y) const{int a=add[y][neg[x]];for(int i=0;i<(int)S.size();i++){if(a==S[i])return i*n+x;if(a==neg[S[i]])return i*n+y;}return -1;}
 Model(int nn,vector<int>s):n(nn),S(s),add(n,vector<int>(n)),neg(n),at(n*s.size(),array<int,2>{-1,-1}){
  for(int i=0;i<n;i++){for(int p=1;p<n;p*=3)neg[i]+=p*((3-i/p%3)%3);for(int j=0;j<n;j++)for(int p=1;p<n;p*=3)add[i][j]+=p*((i/p%3+j/p%3)%3);}
  for(int i=0;i<(int)S.size();i++)for(int x=0;x<n;x++)if(at[i*n+x][0]<0){
   array<int,3> a={i*n+x,i*n+add[x][S[i]],i*n+add[x][neg[S[i]]]};sort(a.begin(),a.end());
   for(int j=0;j<3;j++)at[a[j]]={(int)L.size(),j};L.push_back(a);
  }
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){int a=edge(i,j);if(a<0)continue;for(int k=j+1;k<n;k++){int b=edge(i,k),c=edge(j,k);if(b>=0&&c>=0){array<int,3>d={a,b,c};sort(d.begin(),d.end());T.push_back(d);}}}
 }
};
Model G(81,{1,3,4,9,10,27,30,37}),H(9,{1,3,4});
struct Row{uint32_t d;uint16_t key;uint32_t word;};
struct Plane{array<int,9> id;array<array<int,3>,9> perm;vector<int> J;vector<Row> rows[512];};
vector<Plane>P;vector<int>uses[216];vector<array<uint8_t,216>>actions;
vector<Set> ob;
struct Sweep{ vector<int> order; vector<Q> hit[216]; vector<Q>end; } sw;
const vector<vector<int>> O={
{6,7,8,15,16,17,19,20,22,23,24,25,26,27,28,29,30,31,32,33,34,35},
{1,2,4,5,7,8,10,12,13,14,16,17,21,22,24,25,26,27,30,31,32,33,34},
{0,1,2,7,8,9,10,11,15,17,19,20,21,22,23,25,27,28,29,31,32,33,34,35},
{1,2,3,4,6,8,9,10,11,12,13,14,15,18,19,22,23,25,26,27,28,29,30,31,32,33,34},
{1,2,3,4,7,8,10,11,12,13,15,16,17,19,21,23,24,25,28,29,31,32,34,35},
{3,4,5,7,8,12,13,15,16,20,21,22,23,24,25,26,27,29,30,31,32},
{1,3,5,6,7,8,10,12,13,14,15,17,19,20,21,23,24,25,26,27,28,29,30,31,32,33,35},
{1,3,4,6,7,9,10,11,12,13,15,16,19,20,21,22,23,27,28,29,30,31,35}
};
const int ip[9]={1,3,9,27,81,243,729,2187,6561};int goal;
Q nodes=0,fast=0,solved=0,coveredCases=0;
vector<int>witness;
void populate(){
 set<array<int,3>> seenT;
 for(auto[a,b]:vector<pair<int,int>>{{1,3},{1,9},{3,27},{10,27}}){
  bool seen[81]={};int ab=G.add[a][b];
  for(int x=0;x<81;x++)if(!seen[x]){
   int p[9],k=0;for(int y:{0,b,G.neg[b]})for(int z:{0,a,G.neg[a]}){p[k]=G.add[x][G.add[y][z]];seen[p[k++]]=1;}
   int E[27];for(int i=0;i<3;i++)for(int j=0;j<9;j++)E[9*i+j]=G.edge(p[j],p[H.add[j][H.S[i]]]);
   Plane Q;
   for(int i=0;i<9;i++)for(int j=0;j<3;j++){
    auto[s,h]=G.at[E[H.L[i][j]]];if(j&&s!=Q.id[i])throw runtime_error("line");
    Q.id[i]=s;Q.perm[i][j]=h;
   }
   for(auto t:H.T){array<int,3>v={E[t[0]],E[t[1]],E[t[2]]};sort(v.begin(),v.end());seenT.insert(v);}
   P.push_back(move(Q));
  }
 }
 if(seenT.size()!=864||G.T.size()!=864||P.size()!=36)throw runtime_error("coverage");
 for(int i=0;i<36;i++)for(int j:P[i].id)uses[j].push_back(i);
 for(auto& p:P){for(int i=0;i<9;i++)if(uses[p.id[i]].size()>1)p.J.push_back(i);if(p.J.size()!=6)throw runtime_error("shared");}
 int axis[4]={1,3,9,27};vector<int>S;bool legal[81]={};
 for(int v:G.S){S.push_back(v);S.push_back(G.neg[v]);legal[v]=legal[G.neg[v]]=1;}
 for(int a:S)for(int b:S)for(int c:S)for(int d:S){
  if(!legal[G.add[a][b]]||!legal[G.add[a][c]]||!legal[G.add[b][d]]||!legal[G.add[a][G.add[c][d]]])continue;
  auto plus=[&](int p,int v){return p==0?0:p==1?v:G.neg[v];};
  int F[81];bool image[81]={};for(int x=0;x<81;x++){F[x]=G.add[G.add[plus(x%3,a)][plus(x/3%3,b)]][G.add[plus(x/9%3,c)][plus(x/27%3,d)]];image[F[x]]=1;}
  if(!all_of(image,image+81,[](bool x){return x;}))continue;
  for(int t=0;t<81;t++){array<uint8_t,216> row{};for(int i=0;i<216;i++){int e=G.L[i][0],x=e%81,y=G.add[x][G.S[e/81]];row[i]=G.at[G.edge(G.add[F[x]][t],G.add[F[y]][t])][0];}actions.push_back(row);}
 }
 if(actions.size()!=1296)throw runtime_error("symmetry");
}
void table(bool minonly){
 vector<int>T;for(auto t:H.T)T.push_back((1<<t[0])|(1<<t[1])|(1<<t[2]));
 for(int sm:{63,455}){
  // Second layout shares first and third directions, i.e. 7+448=455.
  vector<int>J;for(int i=0;i<9;i++)if(sm>>i&1)J.push_back(i);
  vector<pair<int,int>> rows[512];uint8_t best[512][729];memset(best,9,sizeof(best));
  vector<int> px(19683);
  for(int z=0;z<19683;z++)for(int j=0;j<6;j++)px[z]+=(z/ip[J[j]]%3)*ip[j];
  function<void(int,int,int,int,int)> rec=[&](int i,int k,int b,int w,int color){
   if(i==9){
    for(int t:T)if(!(color&t)||(color&t)==t)return;
    rows[b].push_back({px[w],w});
    int& no=k;int r=__builtin_popcount(b&~sm);best[b&sm][px[w]]=min<int>(best[b&sm][px[w]],r);
    return;
   }
   auto l=H.L[i];int q=(1<<l[0])|(1<<l[1])|(1<<l[2]);
   for(int u=0;u<3;u++){int m=1<<l[u];rec(i+1,k,b,w+ip[i]*u,color|m);
    if(k<6)rec(i+1,k+1,b|(1<<i),w+ip[i]*u,color|(q^m));
   }
  };
  rec(0,0,0,0,0);int keep=0,all=0;
  for(int b=0;b<512;b++){
   auto& R=rows[b];sort(R.begin(),R.end());R.erase(unique(R.begin(),R.end(),[](auto a,auto b){return a.first==b.first;}),R.end());all+=R.size();
   for(auto [k,w]:R)if(!minonly||__builtin_popcount(b&~sm)==best[b&sm][k])keep++;
  }
  for(auto& p:P){int pwm=0;for(int j:p.J)pwm|=1<<j;if(pwm!=sm)continue;
   for(int b=0;b<512;b++)for(auto[k,z]:rows[b])if(!minonly||__builtin_popcount(b&~sm)==best[b&sm][k]){
    int d=0,w=0;for(int j=0;j<9;j++)w|=p.perm[j][z/ip[j]%3]<<(2*j);
    for(int j=0;j<6;j++){int t=p.J[j];d|=1<<(3*j+p.perm[t][z/ip[t]%3]);}
    p.rows[b].push_back({(uint32_t)d,(uint16_t)k,(uint32_t)w});
   }
  }
  cerr<<"table "<<sm<<" "<<all<<" "<<keep<<"\n";
 }
 for(auto& p:P)if(p.rows[0].size()!=21)throw runtime_error("wrong clean local table");
}
void sieve(){
 set<Set> all;
 for(const auto& v:O){
  set<int>I;for(int p:v)for(int j:P[p].id)I.insert(j);
  for(const auto&R:actions){Set t{};for(int j:I)t[R[j]/64]|=Q(1)<<(R[j]%64);all.insert(t);}
 }
 ob.assign(all.begin(),all.end());
 sort(ob.begin(),ob.end(),[](auto a,auto b){
  int u=0,v=0;for(int i=0;i<4;i++)u+=__builtin_popcountll(a[i]),v+=__builtin_popcountll(b[i]);return u<v;
 });
 int len=(ob.size()+63)/64;sw.end.assign(len,~Q(0));if(ob.size()%64)sw.end.back()=(Q(1)<<(ob.size()%64))-1;
 for(int i=0;i<216;i++){sw.hit[i].assign(len,0);for(int j=0;j<(int)ob.size();j++)if(ob[j][i/64]>>(i%64)&1)sw.hit[i][j/64]|=Q(1)<<(j%64);}
 cerr<<"sieve "<<ob.size()<<" masks\n";
}
inline bool hits(const array<int,5>&a,int k){
 for(int j=0;j<(int)sw.end.size();j++){Q b=0;for(int i=0;i<k;i++)b|=sw.hit[a[i]][j];if(b!=sw.end[j])return false;}return true;
}
Q code(const array<int,5>&a,int n){Q b=0;for(int i=0;i<n;i++)b=(b<<8)|a[i];return b;}
bool canon(const array<int,5>&a,int k){
 Q id=code(a,k);
 for(const auto&R:actions){
  array<int,5>b{};for(int i=0;i<k;i++)b[i]=R[a[i]];
  for(int i=1;i<k;i++){int x=b[i],j=i;while(j&&b[j-1]>x)b[j]=b[j-1],j--;b[j]=x;}
  if(code(b,k)<id)return false;
 }return true;
}
int cnt[36];uint64_t active=(Q(1)<<36)-1;
bool dfs(array<uint8_t,216>D,uint64_t pending,bool material){
 nodes++;
 while(pending){
  int f=__builtin_ctzll(pending);pending^=Q(1)<<f;
  const auto& p=P[f];uint32_t w=0,m=0;for(int i=0;i<6;i++)w|=D[p.id[p.J[i]]]<<(3*i);
  for(auto q:p.rows[cnt[f]])if(!(q.d&~w))m|=q.d;
  if(!m)return false;
  for(int i=0;i<6;i++){
   int j=p.id[p.J[i]],d=(m>>(3*i))&7;
   if(d!=D[j]){D[j]=d;for(int f2:uses[j])if(f2!=f&&(active>>f2&1))pending|=Q(1)<<f2;}
  }
 }
 int best=-1,b=4,s=INT_MAX;
 for(int i=0;i<216;i++)if(uses[i].size()>1&&D[i]&&(D[i]&(D[i]-1))){
  int k=__builtin_popcount(D[i]),z=0,ac=0;for(int j:uses[i])if(active>>j&1)z+=P[j].rows[cnt[j]].size(),ac++;
  if(ac>1&&(k<b||(k==b&&z<s)))b=k,best=i,s=z;
 }
 if(best<0){
  if(material){
   vector<int> out(648,-1);
   for(int f=0;f<36;f++){
    const auto& p=P[f];uint32_t w=0;for(int i=0;i<6;i++)w|=D[p.id[p.J[i]]]<<(3*i);
    auto R=find_if(p.rows[cnt[f]].begin(),p.rows[cnt[f]].end(),[&](Row q){return !(q.d&~w);});
    if(R==p.rows[cnt[f]].end())throw runtime_error("terminal");
    for(int i=0;i<9;i++)for(int j=0;j<3;j++){
     int v=(((R->word>>(2*i))&3)==j)^((cnt[f]>>i)&1),e=G.L[p.id[i]][j];
     if(out[e]>=0&&out[e]!=v)throw runtime_error("seam");out[e]=v;
    }
   }
   if(accumulate(out.begin(),out.end(),0)!=216+goal)throw runtime_error("cost");
   for(auto[i,j,k]:G.T){int q=out[i]+out[j]+out[k];if(q<1||q>2)throw runtime_error("tri");}
   witness=out;
  }
  return true;
 }
 Q next=0;for(int j:uses[best])if(active>>j&1)next|=Q(1)<<j;
 for(int b:{1,2,4})if(D[best]&b){auto E=D;E[best]=b;if(dfs(E,next,material))return true;}
 return false;
}
bool runset(const array<int,5>& A,int n,bool mat){
 bool marked[216]={};for(int i=0;i<n;i++)marked[A[i]]=true;
 for(int f=0;f<36;f++){int b=0;for(int j=0;j<9;j++)if(marked[P[f].id[j]])b|=1<<j;cnt[f]=b;}
 array<uint8_t,216>D;D.fill(7);Q prev=nodes;bool ok=dfs(D,active,mat);if(nodes==prev+1)fast++;return ok;
}

struct WR{uint32_t d,word;uint16_t b;uint8_t c;};
vector<WR> unified[36][512][2];int UMark[36],budget,need;Q wnodes=0,psupp=0;vector<array<uint8_t,36>> pa;
vector<uint64_t> ops36;vector<int> shared;
void unify(){
 for(int p=0;p<36;p++){
  int s=0;for(int j:P[p].J)s|=1<<j;
  vector<map<uint32_t,WR>> R(512);
  for(int b=0;b<512;b++)for(auto q:P[p].rows[b]){
    WR w{q.d,q.word,(uint16_t)b,(uint8_t)__builtin_popcount(b&~s)};
    auto [it,newrow]=R[b&s].try_emplace(w.d,w);if(!newrow&&it->second.c>w.c)it->second=w;
  }
  for(int i=0;i<512;i++)for(auto[d,w]:R[i])unified[p][i][w.c>0].push_back(w);
 }
 for(int i=0;i<216;i++)if(uses[i].size()>1)shared.push_back(i);
 if(shared.size()!=108)throw runtime_error("shared");
 int pline[216];for(int j=0;j<216;j++)pline[j]=uses[j].size()==1?uses[j][0]:-1;
 for(const auto&G:actions){array<uint8_t,36>a{};for(int j=0;j<36;j++){int u=-1;for(int x:P[j].id)if(pline[x]>=0){u=x;break;}int v=pline[G[u]];if(v<0)throw runtime_error("bad plane symmetry");a[j]=v;}pa.push_back(a);}
 for(const auto& m:ob){Q b=0;for(int j=0;j<36;j++){int v=-1;for(int w:P[j].id)if(uses[w].size()==1){v=w;break;}if(v<0)throw runtime_error("private");if(m[v/64]>>(v%64)&1)b|=Q(1)<<j;}ops36.push_back(b);}
}
bool possible(Q t,int k){
 if(k>2)return true;
 Q inter=(Q(1)<<36)-1;
 vector<Q>left;
 for(Q b:ops36)if(!(t&b)){
  if(!k)return false;
  inter&=b;if(k==1&&!inter)return false;
  if(k==2)left.push_back(b);
 }
 if(inter||k<2)return true;
 Q a=*min_element(left.begin(),left.end(),[](Q x,Q y){return __builtin_popcountll(x)<__builtin_popcountll(y);});
 for(Q x=a;x;x&=x-1){Q w=x&-x,m=(Q(1)<<36)-1;for(Q b:left)if(!(b&w)){m&=b;if(!m)break;}if(m)return true;}
 return false;
}
bool weighted(array<uint8_t,216>D,array<uint8_t,36> lo,int tot,Q pending,bool again){
 wnodes++;
 do{
  if(again){pending|=(Q(1)<<36)-1;again=false;}
  while(pending){
   int p=__builtin_ctzll(pending);pending^=Q(1)<<p;auto const& I=P[p];uint32_t w=0,m=0;
   for(int j=0;j<6;j++)w|=D[I.id[I.J[j]]]<<(3*j);
   int min=9,cap=budget-tot+lo[p];
   for(auto z:unified[p][UMark[p]][psupp>>p&1])if(z.c<=cap&&!(z.d&~w)){m|=z.d;min=std::min(min,(int)z.c);}
   if(!m)return false;
   if(min>lo[p]){tot+=min-lo[p];lo[p]=min;again=true;if(tot>budget)return false;}
   for(int j=0;j<6;j++){int x=I.id[I.J[j]],y=(m>>(3*j))&7;if(D[x]!=y){D[x]=y;for(int p0:uses[x])if(p0!=p)pending|=Q(1)<<p0;}}
  }
 }while(again);
 int at=-1,b=4,spill=INT_MAX;
 for(int j:shared)if(D[j]&(D[j]-1)){
  int d=__builtin_popcount(D[j]),s=0;for(int p:uses[j])s+=unified[p][UMark[p]][psupp>>p&1].size();
  if(d<b||(d==b&&s<spill))at=j,b=d,spill=s;
 }
 if(at<0){
  vector<int> out(648,-1);
  for(int p=0;p<36;p++){
   const auto&I=P[p];uint32_t w=0;for(int j=0;j<6;j++)w|=D[I.id[I.J[j]]]<<(3*j);
   const WR*z=nullptr;
   for(auto& u:unified[p][UMark[p]][psupp>>p&1])if(!(u.d&~w)&&(!z||u.c<z->c))z=&u;
   if(!z)throw runtime_error("weighted terminal");
   for(int j=0;j<9;j++)for(int l=0;l<3;l++){
    int v=(((z->word>>(2*j))&3)==l)^((z->b>>j)&1),e=G.L[I.id[j]][l];
    if(out[e]>=0&&out[e]!=v)throw runtime_error("weighted seam");out[e]=v;
   }
  }
  int c=accumulate(out.begin(),out.end(),0);if(c!=216+need+tot)throw runtime_error("weighted cost");
  for(auto[i,j,k]:G.T){int v=out[i]+out[j]+out[k];if(v<1||v>2)throw runtime_error("weighted color");}
  cout<<"WITNESS "<<c<<"\n";for(int v:out)cout<<v;cout<<"\n";return true;
 }
 Q next=0;for(int p:uses[at])next|=Q(1)<<p;
 for(int b:{1,2,4})if(b&D[at]){auto E=D;E[at]=b;if(weighted(E,lo,tot,next,false))return true;}
 return false;
}

Q supporttries=0;
bool run(const array<int,8>& A,int k,int goal){
 Q t=0;bool marked[216]={};for(int j=0;j<k;j++){marked[A[j]]=true;for(int p:uses[A[j]])t|=Q(1)<<p;}
 if(!possible(t,goal-k))return false;
 budget=goal-k;need=k;
 for(int j=0;j<36;j++){int b=0;for(int i:P[j].J)if(marked[P[j].id[i]])b|=1<<i;UMark[j]=b;if(unified[j][b][0].empty()&&unified[j][b][1].empty())return false;}
 vector<int>stabilizer;for(int h=0;h<1296;h++){bool yes=true;for(int i=0;i<k;i++)if(!marked[actions[h][A[i]]]){yes=false;break;}if(yes)stabilizer.push_back(h);}
 vector<Q> left; for(Q m:ops36)if(!(m&t))left.push_back(m);
 Q forced=0,can=0;for(int p=0;p<36;p++){
  bool z=!unified[p][UMark[p]][0].empty(),c=!unified[p][UMark[p]][1].empty();
  if(!z)forced|=Q(1)<<p;if(c)can|=Q(1)<<p;
 }
 if(__builtin_popcountll(forced)>budget)return false;
 auto test=[&](Q mask){
  for(int h:stabilizer){Q im=0;for(Q q=mask;q;q&=q-1)im|=Q(1)<<pa[h][__builtin_ctzll(q)];if(im<mask)return false;}
  psupp=mask;supporttries++;
  int init=__builtin_popcountll(mask);array<uint8_t,216> D;D.fill(7);array<uint8_t,36> lo{};for(int j=0;j<36;j++)lo[j]=(mask>>j)&1;
  return weighted(D,lo,init,(Q(1)<<36)-1,false);
 };
 bool visited=false;
 function<bool(Q,Q,int)> sel=[&](Q mask,Q extra,int used){
  Q branch=0;int count=37;
  for(Q w:left)if(!(w&mask)){
   Q q=w&extra;if(!q)return false;int n=__builtin_popcountll(q);
   if(n<count){count=n;branch=q;if(n==1)break;}
  }
  if(!branch){visited=true;if(test(mask))return true;branch=extra;}
  if(used==budget)return false;
  for(Q y=branch;y;y&=y-1){
   Q bit=y&-y;extra^=bit;if(sel(mask|bit,extra,used+1))return true;
  }
  return false;
 };
 bool win=sel(forced,can&~forced,__builtin_popcountll(forced));if(visited)solved++;return win;
}
bool good(const array<int,8>&A,int k){
 Q id=0;for(int i=0;i<k;i++)id=(id<<8)|A[i];
 for(const auto&R:actions){
  array<int,8>b{};for(int i=0;i<k;i++)b[i]=R[A[i]];
  for(int i=1;i<k;i++){int x=b[i],j=i;while(j&&b[j-1]>x)b[j]=b[j-1],j--;b[j]=x;}
  Q c=0;for(int i=0;i<k;i++)c=(c<<8)|b[i];if(c<id)return false;
 }return true;
}
int main(int argc,char**argv){
 int goal=argc>1?atoi(argv[1]):6, maxshared=argc>2?atoi(argv[2]):2, minshared=argc>3?atoi(argv[3]):0;if(goal<4||goal>6||maxshared<0||maxshared>goal)throw runtime_error("budget");
 populate();table(true);sieve();unify();array<int,8> blank{};
 for(auto v:O){active=0;for(int j:v)active|=Q(1)<<j;array<int,5>X{};if(runset(X,0,false))throw runtime_error("clean obstruction");}
 active=(Q(1)<<36)-1;vector<array<int,8>>layer(1);
 if(minshared==0&&run(blank,0,goal))return 0;cerr<<"layer 0 done "<<wnodes<<" supports "<<supporttries<<"\n";
 for(int k=1;k<=maxshared;k++){
  vector<array<int,8>>next;Q can=0,start=solved;
  for(auto A:layer)for(int j:shared)if(k==1||j>A[k-2]){
   A[k-1]=j;if(!good(A,k))continue;can++;
   if(k<maxshared)next.push_back(A);
   if(k>=minshared&&run(A,k,goal))return 0;
  }
  cerr<<"layer "<<k<<" canonical "<<can<<" solved "<<(solved-start)<<" nodes "<<wnodes<<" supports "<<supporttries<<"\n";layer=move(next);
 }
 cout<<"WEIGHTED EXCLUDED THROUGH "<<216+goal<<" reds with at most "<<maxshared<<" shared doubles; tested "<<solved<<" nodes "<<wnodes<<" supports "<<supporttries<<"\n";
}
```
