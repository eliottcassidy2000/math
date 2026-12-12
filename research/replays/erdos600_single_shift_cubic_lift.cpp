
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <vector>
#include <string>
using namespace std;
using U=uint64_t;
struct W{U a=0,b=0;};
W neg(W x){return {x.b,x.a};}
W sum(W x,W y){return {((~(x.a|x.b))&y.a)|(x.a&(~(y.a|y.b)))|(x.b&y.b),
          ((~(x.a|x.b))&y.b)|(x.b&(~(y.a|y.b)))|(x.a&y.a)};}
struct Elim {
 int n,len,rank=0;vector<vector<W>> R;
 Elim(int n_):n(n_),len((n+63)/64),R(n){}
 bool add(vector<W>&a) {
  for(int j=0;j<len;j++)while(U u=a[j].a|a[j].b){
   int h=countr_zero(u),i=64*j+h;U w=1ull<<h;
   const bool s=a[j].b&w;
   if(R[i].empty()){
    if(s)for(int l=j;l<len;l++)a[l]=neg(a[l]);
    R[i]=a;rank++;return true;
   }
   const auto& r=R[i];
   if(s)for(int l=j;l<len;l++)a[l]=sum(a[l],r[l]);
   else for(int l=j;l<len;l++)a[l]=sum(a[l],neg(r[l]));
  }return false;
 }
};
using gap=array<vector<int>,5>;
int mod(int a){return (a%3+3)%3;}
void set(vector<W>&v,int i,int c){if(c==1)v[i/64].a|=1ull<<(i%64);if(c==2)v[i/64].b|=1ull<<(i%64);}
int get(const vector<W>&v,int i){return ((v[i/64].a>>(i%64))&1)+2*((v[i/64].b>>(i%64))&1);}
bool pass(int k, vector<gap>&T,int round) {
 vector<array<int,2>> pairs;for(int i=0;i<k;i++)for(int j=i;j<k;j++)pairs.push_back({i,j});
 Elim P(pairs.size());vector<W> a(P.len);
 for(auto& L:T){fill(a.begin(),a.end(),W{});for(int i=0;i<(int)pairs.size();i++){
  const auto [j,l]=pairs[i];int s=0;for(auto& R:L)s+=R[j]*R[l];
  set(a,i,mod((j==l?1:2)*s));
 }P.add(a);}
 vector<int> index(k*k*k,-1);int n=0;auto key=[&](int i,int j,int l){array<int,3>b={i,j,l};sort(b.begin(),b.end());return (b[0]*k+b[1])*k+b[2];};
 for(int i=0;i<k;i++)for(int j=i;j<k;j++)for(int l=j;l<k;l++)if(i!=l)index[key(i,j,l)]=n++;
 vector<vector<int>> times(k);
 for(int h=0;h<k;h++)for(auto [i,j]:pairs)times[h].push_back(i==j&&j==h?n+h:index[key(i,j,h)]);
 Elim M(n+k);vector<W> b(M.len);int checked=0;
 for(const auto& r:P.R)if(!r.empty()){
  vector<pair<int,int>> sparse;
  for(int i=0;i<(int)pairs.size();i++)if(int x=get(r,i))sparse.push_back({i,x});
  for(auto& v:times){fill(b.begin(),b.end(),W{});for(auto [i,c]:sparse)set(b,v[i],c);M.add(b);}
  if(++checked%100==0)cerr<<"round "<<round<<" k="<<k<<" checked="<<checked<<" rank="<<M.rank<<'\n';
 }
 vector<int> free;
 for(int i=0;i<k;i++)if(M.R[n+i].empty())free.push_back(i);
 cout<<"round "<<round<<" k="<<k<<" quad="<<P.rank<<" cubicRank="<<M.rank<<" free="<<free.size()<<endl;
 if((int)free.size()==k)return false;
 vector<vector<int>> C(k,vector<int>(free.size(),0));for(int j=0;j<(int)free.size();j++)C[free[j]][j]=1;
 for(int i=k-1;i>=0;i--)if(!M.R[n+i].empty())for(int j=i+1;j<k;j++)if(int c=get(M.R[n+i],n+j))for(int l=0;l<(int)free.size();l++)C[i][l]=mod(C[i][l]-c*C[j][l]);
 for(auto&g:T)for(auto&z:g){vector<int> v(free.size());for(int i=0;i<k;i++)if(z[i])for(int j=0;j<(int)free.size();j++)v[j]=(v[j]+z[i]*C[i][j])%3;z.swap(v);}
 return true;
}
int main(int argc,char**argv){
 int k,n;cin>>k>>n;vector<gap>T(n);string a;for(auto&g:T)for(auto&r:g){cin>>a;for(char c:a)r.push_back(c-'0');}
 int turn=0, lim=argc>1?stoi(argv[1]):100;while(k&&turn<lim){if(!pass(k,T,turn++))break;k=T[0][0].size();}
 if(k){cerr<<"Unresolved dimension "<<k<<'\n';if(argc>2){freopen(argv[2],"w",stdout);cout<<k<<" "<<T.size()<<'\n';for(auto&g:T)for(auto&v:g){for(int c:v)cout<<c;cout<<'\n';}}}
}
