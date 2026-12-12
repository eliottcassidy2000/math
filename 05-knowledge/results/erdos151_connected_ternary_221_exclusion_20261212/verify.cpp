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
    int r=__builtin_popcount(b&~sm);best[b&sm][px[w]]=min<int>(best[b&sm][px[w]],r);
    return;
   }
   auto l=H.L[i];int q=(1<<l[0])|(1<<l[1])|(1<<l[2]);
   for(int u=0;u<3;u++){int m=1<<l[u];rec(i+1,k,b,w+ip[i]*u,color|m);
    if(k<5)rec(i+1,k+1,b|(1<<i),w+ip[i]*u,color|(q^m));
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
int main(int argc,char**argv){
 goal=argc>1?atoi(argv[1]):5;if(goal<4||goal>5)throw runtime_error("bad goal");
 populate();table(true);sieve();array<int,5> blank{};
 for(int h=0;h<(int)O.size();h++){active=0;for(int j:O[h])active|=Q(1)<<j; if(runset(blank,0,false)){cerr<<"clean obstruction #"<<h<<" unexpectedly survives, nodes "<<nodes<<"\n";throw runtime_error("clean obstruction");}}
 active=(Q(1)<<36)-1;nodes=fast=0;
 vector<array<int,5>> layer(1);
 for(int k=1;k<goal;k++){
  vector<array<int,5>> next;
  for(auto A:layer)for(int j=k==1?0:A[k-2]+1;j<216;j++){
   A[k-1]=j;if(canon(A,k))next.push_back(A);
  }
  cerr<<"layer "<<k<<" "<<next.size()<<"\n";layer=move(next);
 }
 for(auto A:layer)for(int j=A[goal-2]+1;j<216;j++){
  A[goal-1]=j;if(!hits(A,goal)||!canon(A,goal))continue;
  solved++;
  if(runset(A,goal,true)){cout<<"WITNESS ";for(int x:A)cout<<x<<",";cout<<"\n";for(int x:witness)cout<<x;cout<<"\n";return 0;}
 }
 cout<<"EXCLUDED "<<216+goal<<" cases "<<solved<<" nodes "<<nodes<<" fast "<<fast<<"\n";
}