#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <set>
#include <vector>
using namespace std;
int bit(int x, int i){return (x>>i)&1;}
struct Chart {
 int n,k;
 int idx[8][8]{};
 vector<vector<int>> tab;
 vector<int> base;
 Chart(int n):n(n){
  k=0;
  for(int i=1;i<n;i++)for(int j=i+1;j<n;j++)idx[i][j]=idx[j][i]=k++;
  for(int a=0;a+1<n;a++){
   int p[8];for(int i=0;i<n;i++)p[i]=i;swap(p[a],p[a+1]);
   auto f=[&](int i,int j)->pair<int,int>{
    int u=p[i],v=p[j];if(u>v)swap(u,v);
    return {u?1<<idx[u][v]:0,int(p[i]>p[j])};
   };
   vector<int> col(k,0);int b=0;
   for(int i=1;i<n;i++)for(int j=i+1;j<n;j++){
    auto x=f(i,j),y=f(0,i),z=f(0,j);
    b|=(x.second^y.second^z.second)<<idx[i][j];
    int L=x.first^y.first^z.first;
    for(int l=0;l<k;l++)if(bit(L,l))col[l]|=1<<idx[i][j];
   }
   vector<int> lookup(3*128,0);
   for(int c=0;c<3;c++)for(int m=1;m<128;m++){
    int z=__builtin_ctz((unsigned)m),j=c*7+z;
    lookup[c*128+m]=lookup[c*128+(m&(m-1))]^(j<k?col[j]:0);
   }
   base.push_back(b);tab.push_back(lookup);
  }
 }
 int move(int x,int i)const {
  auto &t=tab[i];return base[i]^t[x&127]^t[128+((x>>7)&127)]^t[256+(x>>14)];
 }
 int sign(int x,int i,int j) const{
  if(i>j)return -sign(x,j,i);
  return i&&bit(x,idx[i][j])?-1:1;
 }
 int pf(int x,int mask) const{
  if(!mask)return 1;
  int i=__builtin_ctz((unsigned)mask);mask^=1<<i;
  int s=0,t=1;
  for(int rest=mask;rest;rest&=rest-1){
   int j=__builtin_ctz((unsigned)rest);
   s+=t*sign(x,i,j)*pf(x,mask^(1<<j));t=-t;
  }
  return s;
 }
 vector<int> profile(int x,int mask) const {
  vector<int> w;
  for(int i=0;i<n;i++)if(bit(mask,i))w.push_back(abs(pf(x,mask^(1<<i))));
  sort(w.begin(),w.end());return w;
 }
};
int fact(int n){int r=1;for(;n;n--)r*=n;return r;}
int main(){
 vector<int> previous{0};
 for(int n:{3,4,5,6,7,8}){
  Chart a(n);vector<char> seen(1<<a.k,false);
  map<int,int> aut;
  map<vector<int>,vector<int>> weights;
  map<vector<vector<int>>,vector<int>> decks;
  map<pair<int,vector<vector<int>>>,int> refined;
  map<vector<int>,vector<int>> fullDeck;
  map<int,int> phases; vector<int> reps; vector<int> color(1<<a.k,-1), representative(1<<a.k,-1);
  int N=0, full=(1<<n)-1;
  for(int x=0;x<(1<<a.k);x++){
   if(seen[x])continue;
   vector<int> orbit{x};seen[x]=true;color[x]=0;representative[x]=x;bool odd=false;
   for(size_t j=0;j<orbit.size();j++){
    int y=orbit[j];
    for(int i=0;i<n-1;i++){
     int z=a.move(y,i);
     if(!seen[z]){seen[z]=true;orbit.push_back(z);color[z]=1^color[y];representative[z]=x;}
     else if(color[z]==color[y])odd=true;
    }
   }
   reps.push_back(x);int size=orbit.size();assert(fact(n)%size==0);
   aut[fact(n)/size]++;N++;
   if(n==7){weights[a.profile(x,full)].push_back(x);if(x==0||x==12)cout<<"n7 witness auto "<<x<<" "<<fact(n)/size<<"\n";}
   if(n%2==0){int opp=x^((1<<a.k)-1);bool converse=representative[opp]==x && (color[opp]^(n/2%2));phases[odd?0:converse?1:2]++;}
   if(n==8){
    vector<vector<int>> d;
    for(int i=0;i<n;i++)d.push_back(a.profile(x,full^(1<<i)));
    sort(d.begin(),d.end());decks[d].push_back(x);refined[{abs(a.pf(x,full)),d}]++;
   }
   {
    vector<int> ids;
    for(int off=0;off<n;off++){
     vector<int> V;for(int t=0;t<n;t++)if(t!=off)V.push_back(t);
     int code=0,b=0;
     for(int i=1;i<(int)V.size();i++)for(int j=i+1;j<(int)V.size();j++,b++)code|=(a.sign(x,V[0],V[i])*a.sign(x,V[i],V[j])*a.sign(x,V[0],V[j])<0)<<b;
     ids.push_back(previous.at(code));
    }
    sort(ids.begin(),ids.end());fullDeck[ids].push_back(x);
   }
  }
  cout<<"n "<<n<<" classes "<<N<<" aut orders (order:frequency)";
  for(auto [k,v]:aut)cout<<" "<<k<<":"<<v;
  cout<<"\n";
  int exceptional=0;
  for(auto [d,v]:fullDeck)for(int i=0;i<(int)v.size();i++)for(int j=i+1;j<(int)v.size();j++){
   if(representative[v[i]^((1<<a.k)-1)]!=v[j]){
    exceptional++;cout<<"nonconverse deck collision "<<v[i]<<" "<<v[j]<<" deck";
    for(int k:d)cout<<" "<<k;cout<<"\n";
   }
  }
  const int classes[]={0,0,0,1,2,2,6,12,79};
  const int deck_sizes[]={0,0,0,1,1,2,5,12,67};
  const int exceptions[]={0,0,0,0,1,0,1,0,2};
  assert(N==classes[n]&&fullDeck.size()==deck_sizes[n]&&exceptional==exceptions[n]);
  if(n==8){
   assert(phases[0]==2&&phases[1]==44&&phases[2]==33);
   assert(representative[151]==151&&representative[175]==175);
   vector<int> test{2,2,2,2,2,2,80,80};
   vector<int> pair{151,175};
   assert(fullDeck[test]==pair);
   assert(abs(a.pf(151,full))==9&&abs(a.pf(175,full))==9);
  }
  cout<<"decks "<<fullDeck.size()<<" nonconverse pairs "<<exceptional<<"\n";
  if(n==8){int count=0;for(int z:reps)if(representative[z^((1<<a.k)-1)]==z)count++;cout<<"self converse classes "<<count<<"\n";}
  if(n%2==0){cout<<"phase";for(auto [k,v]:phases)cout<<" "<<k<<":"<<v;cout<<"\n";}
  if(n==7){
   cout<<"odd weights profiles: "<<weights.size()<<"\n";
   for(auto [w,v]:weights)if(v.size()>1){
    cout<<"collision weights";for(int z:w)cout<<" "<<z;
    cout<<" codes";for(int z:v)cout<<" "<<z;cout<<"\n";
   }
  }
  if(n==8){
   cout<<"eight weight decks "<<decks.size()<<" refined "<<refined.size()<<" full decks "<<fullDeck.size()<<"\n";

   for(auto [d,v]:decks)if(v.size()>1){
    cout<<"collision codes";for(int z:v)cout<<" "<<z;cout<<"\n";
   }
  }
  previous=move(representative);
 }
}
