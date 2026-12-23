// Marked tournaments for signed dyadic offsets. See the accompanying proof.
#include <stdexcept>
#include <iostream>
#include <array>
#include <vector>
#include <set>
#include <map>
#include <string>
#include <cassert>
#include <algorithm>
using namespace std;
struct Test{
 int slope,fac,num;
 Test(int m,int f,int n):slope(m),fac(f),num(n){}
};
const Test tests[]={
 {61425,1,-10593},{10605,1,4091},{4455,7,-1875},{855,7,690},
 {165,7,-1214},{165,7,500},{135,49,-329},{135,49,111},{135,343,-47},
 {3,49,-18},{3,49,35},{3,16807,-1},{3,2401,2},
 {9,7,-300},{9,7,540},{9,1,2326},
 {27,7,-304},{27,7,444},{27,343,-36},{27,343,15},
 {975,49,-317}
};

int P(int u){return u<=1?0:P(u/2)+u%2*(u/2+(u/2)%2);}
struct Hit {int v=60; int vstrong=60;int mask=-1,u=0;string graph;};
struct Goal {
 int m;
 map<long long,Hit> need;
};
map<int,Goal> all;
map<int,vector<array<int,3>>> by;
void init(){
 for(auto t:tests){
  for(int a=1;a<=t.fac;a*=7){
   int m=t.slope*a;auto &g=all[m];g.m=m;
   for(int i=1;i<2*abs(t.num);i+=2)g.need[(t.num>0?1:-1)*a*i];
  }
 }
 for(auto &[m,g]:all)for(int i=1;i<=m;i+=2)if(m%i==0)by[m/i].push_back({m,P(i),i});
}
int n,N;
using A=array<int,10>;
struct D {
 int h=0,l[10]{},c[10][10]{},lin[10]{},z=0;
 void calc(A a){
  // b and r count paths ending and beginning at the specified vertex.
  static int b[512][10],r[512][10];
  for(int s=1;s<=N;s++) for(int i=s;i;i&=i-1){
    int j=__builtin_ctz(i),t=s^(1<<j),p=!t,q=!t;
    for(int k=t&~a[j];k;k&=k-1)p+=b[t][__builtin_ctz(k)];
    for(int k=t&a[j];k;k&=k-1)q+=r[t][__builtin_ctz(k)];
    b[s][j]=p;r[s][j]=q;
    if(s==N)h+=p;
  }
  // c[i][j] counts ordered split paths, first ending at i and second starting at j.
  for(int s=1;s<N;s++)for(int i=s;i;i&=i-1){
    int j=__builtin_ctz(i),p=b[s][j];if(!p)continue;
    for(int k=N^s;k;k&=k-1)c[j][__builtin_ctz(k)]+=p*r[N^s][__builtin_ctz(k)];
  }
  for(int i=0;i<n;i++){
    l[i]=b[N][i];lin[i]=r[N][i]-l[i];
    for(int j=0;j<n;j++){l[i]+=c[i][j];lin[i]+=c[j][i];}
    z+=l[i];
  }
 }
};
void test(string s,int expected=0,int mark=0){
 n=2;while(n*(n-1)/2<int(s.size()))n++;
 if(n>9 || n*(n-1)/2!=int(s.size()) || s.find_first_not_of("01")!=string::npos) throw runtime_error("bad triangle");
 N=(1<<n)-1; if(mark>N)throw runtime_error("bad mask");
 A a{};int z=0;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(s[z++]=='1')a[i]|=1<<j;else a[j]|=1<<i;
 A e=a;
 for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(e[j]>>i&1)e[j]|=e[i];
 int sinks=N;for(int j=0;j<n;j++)sinks&=e[j]|(1<<j);
 D d;d.calc(a);
 int h=d.h;
 static int t[512],k[512];
 t[0]=d.z;k[0]=d.h;
 for(int mask=0;mask<=N;mask++){
   if(mask){
    int i=__builtin_ctz(mask),s=mask&(mask-1);
    t[mask]=t[s]-d.l[i];k[mask]=k[s]+d.lin[i];
    for(int m=s;m;m&=m-1){int j=__builtin_ctz(m);k[mask]-=d.c[i][j]+d.c[j][i];}
   }
   if(expected && mask==mark && (k[mask]!=expected || h!=(expected>200?315:45) || h+t[mask]!=(expected>200?2436:174) || !(sinks&~mask)))throw runtime_error("eight readings");
   if(expected)continue;
   int f=h+t[mask],v=__builtin_ctz(f),b=f>>v;
   auto it=by.find(b);
   if(it==by.end())continue;
   for(auto [M,p,u]:it->second){
    long long offset=k[mask]-1LL*h*p;
    auto &goal=all.at(M).need;auto j=goal.find(offset);
    if(j==goal.end())continue;
    auto &w=j->second;
    w.v=min(w.v,v);
    if((sinks&~mask) && w.vstrong>v){w.vstrong=v;w.mask=mask;w.u=u;w.graph=s;}
   }
 }
}
int main(int argc,char**argv){
 test("110101101110111",129,30);
 test("110011110110111",131,29);
 test("1110111111111111111111101110",133,237);
 test("110101101110111",135,23);
 test("110011110110111",137,30);
 test("110011110110111",139,23);
 test("111001111111111111111111111011100101",945,488);
 test("111111111100111111011111101001111111",973,492);
 init();
 string s;
 while(cin>>s){
 test(s);
 }
 int index=0;
 const int bounds[]={4,3,5,4,10,6,9,4,6,12,10,4,6,13,11,13,12,9,10,5,7};
 for(auto t:tests){
  int S=0;
  for(int i=1;i<2*abs(t.num);i+=2)for(int a=1;a<=t.fac;a*=7){
    auto &w=all.at(t.slope*a).need.at((t.num>0?1:-1)*i*a);
    S=max(S,w.vstrong);
  }
  if(S>bounds[index++])throw runtime_error("missing witness");
  cout<<t.slope<<" "<<t.fac<<" "<<t.num<<" for e >= "<<S+1<<'\n';
 }
 if(argc==3){
  auto &w=all.at(stoi(argv[1])).need.at(stoll(argv[2]));
  cout<<"Triangle "<<w.graph<<" mask "<<w.mask<<" odd multiplier "<<w.u<<" shift "<<w.vstrong<<'\n';
 }
}
