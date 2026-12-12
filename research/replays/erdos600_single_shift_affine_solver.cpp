#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
using U=uint64_t;
using namespace std;
int mod(int x){int y=x%3;return y<0?y+3:y;}
struct Row {U a=0,b=0;int c=0;};
Row addrow(Row x,Row y){
  return {((~(x.a|x.b))&y.a)|(x.a&(~(y.a|y.b)))|(x.b&y.b),
          ((~(x.a|x.b))&y.b)|(x.b&(~(y.a|y.b)))|(x.a&y.a), mod(x.c+y.c)};
}
Row neg(Row x){return {x.b,x.a,mod(-x.c)};}
struct State{array<Row,64> p{}; U piv=0; int rank=0;};
Row equation(State& B,Row x,bool build){
 while(U u=x.a|x.b){
  U w=u&-u;int j=countr_zero(w);
  if(!(B.piv&w)){if(build){if(x.b&w)x=neg(x);B.p[j]=x;B.piv|=w;B.rank++;}return x;}
  x=addrow(x,(x.a&w)?neg(B.p[j]):B.p[j]);
 }return x;
}
Row full(const State& B,Row x){
 while(U u=(x.a|x.b)&B.piv){U w=u&-u; const auto& q=B.p[countr_zero(w)];x=addrow(x,(x.a&w)?neg(q):q);}
 return x;
}
int tri[243][5], A[243][243],N[243],units[]={1,3,9,27,81};
int maybe[243][3], amask, opposite[21];vector<int> G;
void init(){
 for(int i=0;i<243;i++){int t=i,nz=0,last=0;bool ok=true;
  for(int j=0;j<5;j++){int v=t%3; t/=3;tri[i][j]=v;N[i]+=mod(-v)*units[j];
   if(v){nz++;if(last&&v!=last)ok=false;last=v;}}
  if(i==0||(nz==3&&ok))G.push_back(i);
 }
 for(int i=0;i<243;i++)for(int j=0;j<243;j++)for(int l=0;l<5;l++)A[i][j]+=mod(tri[i][l]+tri[j][l])*units[l];
 amask=(1<<G.size())-1;
 for(int i=0;i<(int)G.size();i++)opposite[i]=find(G.begin(),G.end(),N[G[i]])-G.begin();
 for(int a=1;a<243;a++)for(int v=0;v<(int)G.size();v++){
  int c=0;for(int j=0;j<5;j++)c+=tri[a][j]*tri[G[v]][j];maybe[a][c%3]|=1<<v;
 }
}
struct Model{
 int k;vector<array<Row,5>> gaps;vector<array<Row,243>> comb;
 unordered_map<int,vector<pair<int,int>>> forced;
 long long nodes=0,dead=0,passes=0,complete=0,added=0,limit=0;
 vector<long long> depth;
 Model(int k_,vector<array<Row,5>> t,long long max):k(k_),gaps(move(t)),limit(max),depth(k+1){
  comb.resize(gaps.size());
  for(int i=0;i<(int)gaps.size();i++)for(int a=1;a<243;a++)for(int j=0;j<5;j++){
   if(tri[a][j])comb[i][a]=addrow(comb[i][a],tri[a][j]==1?gaps[i][j]:neg(gaps[i][j]));
  }
 }
 pair<int,int> feasible(const State& B,int i){
  array<Row,5> loc{};int lic[5],lc=0, can=amask;
  for(int j=0;j<5;j++){
   Row x=full(B,gaps[i][j]);x.c=mod(-x.c);int y=units[j];
   for(int t=0;t<lc;t++){
    U u=loc[t].a|loc[t].b,w=u&-u;if(!((x.a|x.b)&w))continue;
    bool s=x.a&w; x=addrow(x,s?neg(loc[t]):loc[t]);y=A[y][s?N[lic[t]]:lic[t]];
   }
   if(U u=x.a|x.b){if(x.b&(u&-u)){x=neg(x);y=N[y];}loc[lc]=x;lic[lc++]=y;}
   else if(!(can&=maybe[y][x.c]))return {0,0};
  }
  return {can,lc};
 }
 const vector<pair<int,int>>& forces(int can){
  auto [it,fresh]=forced.try_emplace(can);if(!fresh)return it->second;
  int piv[5]={};
  for(int y=1;y<243;y++)for(int c=0;c<3;c++)if((can&maybe[y][c])==can){
   int a=y;for(int j=0;j<5&&a;j++){int v=tri[a][j];if(!v)continue;
    if(piv[j])a=A[a][v==1?N[piv[j]]:piv[j]];
    else{piv[j]=v==1?a:N[a];it->second.push_back({y,c});break;}}
   break;
  }
  return it->second;
 }
 void dfs(State B,bool nonzero){
  if(++nodes>limit)throw runtime_error("limit");
  if(nodes%100000==0)cerr<<k<<" visited "<<nodes<<", current rank "<<B.rank<<'\n';
  depth[B.rank]++;int which, choices, few, localRank;
  while(true){
   bool grow=false;which=-1;choices=0;few=22;localRank=-1;
   for(int i=0;i<(int)gaps.size();i++){
    auto [can,r]=feasible(B,i);if(!can){dead++;return;}
    int n=popcount((unsigned)can);
    if(n<21)for(auto [y,c]:forces(can)){
     int before=B.rank;Row z=comb[i][y];z.c=c;z=equation(B,z,true);
     if(!(z.a|z.b)&&z.c)throw runtime_error("inconsistent consequence");
     if(B.rank!=before){grow=true;added++;if(z.c)nonzero=true;}
    }
    if(n>1&&(n<few||(n==few&&r>localRank))){which=i;few=n;choices=can;localRank=r;}
   }
   if(!grow)break;
  }
  if(B.rank==k){complete++;passes+=nonzero;return;}
  if(which<0)throw runtime_error("unconstrained direction");
  for(int v=0;v<(int)G.size();v++)if(choices>>v&1){
   if(!nonzero&&v>opposite[v])continue;
   State C=B;
   for(int j=0;j<5;j++){Row z=gaps[which][j];z.c=tri[G[v]][j];z=equation(C,z,true);if(!(z.a|z.b)&&z.c)throw runtime_error("bad lift");}
   if(C.rank<=B.rank)throw runtime_error("no rank progress");
   dfs(C,nonzero||v!=0);
  }
 }
};
int main(int argc,char**argv){
 init();int k,n;cin>>k>>n;vector<array<Row,5>> T(n);string a;
 for(auto&g:T)for(auto&r:g){cin>>a;for(int j=0;j<k;j++){if(a[j]=='1')r.a|=1ull<<j;if(a[j]=='2')r.b|=1ull<<j;}}
 Model M(k,move(T),argc>1?stoll(argv[1]):20000000);bool done=true;
 try{M.dfs({},false);}catch(const exception& e){done=false;cerr<<e.what()<<'\n';}
 cout<<"k="<<k<<" done="<<done<<" nodes="<<M.nodes<<" dead="<<M.dead<<" passes="<<M.passes<<" complete="<<M.complete<<" forced="<<M.added<<'\n';for(auto z:M.depth)cout<<z<<' ';cout<<'\n';return !done;
}