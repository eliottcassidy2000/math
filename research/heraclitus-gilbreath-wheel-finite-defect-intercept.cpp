#include <algorithm>
#include <array>
#include <iostream>
#include <vector>
using namespace std; using I=long long;
struct S{I v;int a,k,e;};
static inline void put(S& x,S y){if(y.v>x.v||(y.v==x.v&&y.k>x.k))x=y;}
int main(int argc,char**argv){
 int pmax=stoi(argv[1]),W=2; I A=stoll(argv[2]),B=stoll(argv[3]),rho=stoll(argv[4]);
 vector<int> p,sites;for(int q:{3,5,7,11,13,17,19,23})if(q<=pmax){p.push_back(q);W*=q;}
 for(int x=1;x<W;x+=2){bool ok=true;for(int q:p)if(!(x%q)){ok=false;break;}if(ok)sites.push_back(x);}
 S answer={0,1,0,0};int end=1,phase=0;
 for(int init=0;init<2;init++){
   array<S,4> M;M.fill({-(1LL<<60),0,0,0});
   for(int lap=0;lap<5;lap++)for(int s:sites){
     int x=lap*W+s,r=(x>>1)&1;
     auto N=M;
     for(int b=0;b<4;b++){int mis=((b/2)^r)!=(b%2),j=2*r+1-(b%2);S y=M[b];y.v+=W*(A-B*mis);y.k++;y.e+=mis;put(N[j],y);}
     if(lap==0)put(N[2*r+init],{rho*x,x,0,0});
     M=N;
     S y=M[2*r+init];y.v-=rho*x;
     if(y.v>answer.v||(y.v==answer.v&&y.k>answer.k)){answer=y;end=x;phase=init;}
   }
 }
 cout<<W<<" "<<A<<" "<<B<<" "<<rho<<" "<<answer.v<<" "<<answer.a<<" "<<end<<" "<<answer.k<<" "<<answer.e<<" "<<phase<<"\n";
}

