#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <set>
#include <string>
#include <vector>
using namespace std;using U=uint64_t;
using Pt=array<int,4>;using Pa=array<int,2>;using Perm=array<int,81>;
int mod(int n){int r=n%3;return r<0?r+3:r;}
Pt V[81];int Q(Pt a){return mod(a[0]*a[1]+a[2]*a[2]+a[3]*a[3]);}
int idx(Pt a){return mod(a[0])+3*mod(a[1])+9*mod(a[2])+27*mod(a[3]);}
int add(int a,int b,int c=1){Pt z=V[a];for(int j=0;j<4;j++)z[j]+=c*V[b][j];return idx(z);}
bool G[81][81];vector<Pa> pairs;int pids[81][81];vector<int> nbs[81];
bool compat(Pa e,Pa f){
 for(int a=0;a<2;a++)for(int b=0;b<2;b++)if(e[a]==f[b]||(G[e[a]][f[b]]&&G[e[1-a]][f[b]]&&G[e[a]][f[1-b]]))return false;
 return true;
}
struct W{U a=0,b=0;};
W neg(W x){return {x.b,x.a};}
W plus_(W x,W y){return {((~(x.a|x.b))&y.a)|(x.a&(~(y.a|y.b)))|(x.b&y.b),((~(x.a|x.b))&y.b)|(x.b&(~(y.a|y.b)))|(x.a&y.a)};}
int rank0(const vector<Pa>& c,bool sym){
 const int n=c.size(),l=(n+63)/64;vector<vector<W>> piv(n);int k=0;
 int slot[81][81],sg[81][81];
 for(int x=0;x<81;x++)for(int y=0;y<81;y++)slot[x][y]=-1;
 for(int i=0;i<n;i++){const auto [x,y]=c[i];slot[x][y]=slot[y][x]=i;sg[x][y]=1;sg[y][x]=sym?1:-1;}
 vector<W> row(l);
 for(int x=0;x<81;x++)for(int y=0;y<81;y++){
  fill(row.begin(),row.end(),W{});
  auto put=[&](int x,int y,int sign){int j=slot[x][y];if(j<0)return;U b=1ull<<(j%64);row[j/64]=plus_(row[j/64],sg[x][y]*sign==1?W{b,0}:W{0,b});};
  for(int z:nbs[x])put(z,y,1);for(int z:nbs[y])put(x,z,-1);
  bool done=false;
  for(int j=0;j<l&&!done;j++)while(U a=row[j].a|row[j].b){
   const int h=countr_zero(a),i=64*j+h;const U b=1ull<<h;bool s=row[j].b&b;
   if(piv[i].empty()){if(s)for(int t=j;t<l;t++)row[t]=neg(row[t]);piv[i]=row;
     if(++k==n)return k;done=true;break;}
   const auto& p=piv[i];if(s)for(int t=j;t<l;t++)row[t]=plus_(row[t],p[t]);
   else for(int t=j;t<l;t++)row[t]=plus_(row[t],neg(p[t]));
  }
 }
 return k;
}

struct Panel {
 int dim, n, WN;vector<vector<W>> vec;
 Panel(const char* file){
  ifstream in(file);in>>dim>>n>>WN;in>>hex;
  vec.assign(n,vector<W>(WN));
  for(auto& r:vec)for(auto&v:r)in>>v.a>>v.b;
  if(!in)throw 1;
 }
 int rank(Pa e,Pa f,int target)const{
  vector<vector<W>> piv(dim);int rn=0;
  for(int j=0;j<n;j++){if(!compat(e,pairs[j])||!compat(f,pairs[j]))continue;
   auto row=vec[j];bool done=false;
   for(int w=0;w<WN&&!done;w++)while(U u=row[w].a|row[w].b){
    int l=countr_zero(u),i=64*w+l;bool s=(row[w].b>>l)&1;
    if(piv[i].empty()){if(s)for(int k=w;k<WN;k++)row[k]=neg(row[k]);piv[i]=row;if(++rn==target)return rn;done=true;break;}
    const auto&p=piv[i];if(s)for(int k=w;k<WN;k++)row[k]=plus_(row[k],p[k]);else for(int k=w;k<WN;k++)row[k]=plus_(row[k],neg(p[k]));
   }
  }return rn;
 }
};
int main(){
 for(int i=0;i<81;i++)for(int j=0,b=i;j<4;j++,b/=3)V[i][j]=b%3;
 int v=0;while(Q(V[v])!=1)v++;
 for(int x=0;x<81;x++)for(int y=0;y<81;y++){
  G[x][y]=x!=y&&Q(V[add(x,y,-1)])==0;
  if(x==y||G[x][y])nbs[x].push_back(y);
  if(x<y&&!G[x][y]){pids[x][y]=pids[y][x]=pairs.size();pairs.push_back({x,y});}
 }
 Perm I;for(int i=0;i<81;i++)I[i]=i;
 vector<Perm> gens;for(int w=1;w<81;w++)if(w<add(0,w,-1)&&Q(V[w])){
  Perm f;for(int x=0;x<81;x++){int p=mod(Q(V[add(x,w)])-Q(V[x])-Q(V[w]));f[x]=add(x,w,-p*Q(V[w]));}gens.push_back(f);
 }
 set<Perm> have{I};vector<Perm> group{I};
 for(size_t j=0;j<group.size();j++)for(const auto& s:gens){
  Perm f;for(int i=0;i<81;i++)f[i]=s[group[j][i]];
  if(have.insert(f).second)group.push_back(f);
 }
 vector<Perm> stab;for(auto f:group)if(f[v]==v||f[v]==add(0,v,-1)){
   if(f[v]!=v)for(int& x:f)x=add(x,v);
   stab.push_back(f);
 }
 Pa e={0,v};set<int> left;for(int i=0;i<(int)pairs.size();i++)if(compat(e,pairs[i]))left.insert(i);
 Panel a("moment1.txt"),b("moment2.txt");
 cout<<"isometries "<<group.size()<<" stab "<<stab.size()<<" partners "<<left.size()<<'\n';
 while(!left.empty()){
  int i=*left.begin();auto f=pairs[i];set<int> got;
  for(const auto& a:stab)got.insert(pids[a[f[0]]][a[f[1]]]);
  for(int j:got)if(!left.erase(j))return 2;
  vector<Pa> c;for(auto g:pairs)if(!compat(e,g)||!compat(f,g))c.push_back(g);
  int s=rank0(c,true),t=rank0(c,false);int ar=(t==(int)c.size()?387:a.rank(e,f,387)),br=(s==(int)c.size()?962:b.rank(e,f,962));
  cout<<f[0]<<' '<<f[1]<<' '<<got.size()<<' '<<c.size()<<' '<<s<<' '<<t<<' '<<ar<<' '<<br<<endl;
 }
}
