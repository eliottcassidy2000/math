#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <algorithm>
using namespace std;
struct V{
  // empty, odd, even, closed_odd, closed_even
  long long f[2][5][5],a[2][5];
  V(){memset(this,0,sizeof(V));f[0][0][0]=f[1][0][0]=a[0][0]=a[1][0]=1;}
  void step(const V &v,int m){
   *this=v;
   int s[2]={m&1,m>>1};
   for(int k=0;k<2;k++){
    if(s[k]){
     a[k][1]+=v.a[k][0];
    }
    a[k][2]+=v.a[k][1];a[k][1]+=v.a[k][2];
    if(!s[k]){
      a[k][4]+=v.a[k][1];a[k][3]+=v.a[k][2];
    }
   }
   for(int k=0;k<2;k++)for(int i=0;i<5;i++){
    auto &t=f[k];auto &o=v.f[k];
    if(s[0])t[1][i]+=o[0][i];
    t[2][i]+=o[1][i];t[1][i]+=o[2][i];
    if(!s[k]){
      t[4][i]+=o[1][i];t[3][i]+=o[2][i]+(s[0]?o[0][i]:0);
    }
    if(s[1])t[i][1]+=o[i][0];
    t[i][2]+=o[i][1];t[i][1]+=o[i][2];
    if(!s[1-k]){
      t[i][4]+=o[i][1];t[i][3]+=o[i][2]+(s[1]?o[i][0]:0);
    }
   }
  }
  long long first()const{return a[0][4]+a[1][4]+f[1][4][3]+f[1][3][4]+f[1][0][3];}
  long long second()const{return f[0][4][4];}
};
const int C=21463,D=1155;
long long leaves[20],hits;
void visit(int i,const V &v){
 for(int j=(!i);j<4;j++){
  V u;u.step(v,j);
  if(u.first()>C||u.second()>D)continue;
  if(j!=3){
   leaves[i+1]++;
   if(u.first()==C&&u.second()==D)hits++;
  }
  if(i+1<19)visit(i+1,u);
 }
}
int main(){
 // Check the input convention independently on every chain of width 5.
 for(int k=0;k<1024;k++){
  V v;
  for(int j=0;j<5;j++){V u;u.step(v,(k>>(2*j))&3);v=u;}
  printf("%lld %lld\n",v.first(),v.second());
 }
 V v;visit(0,v);
 for(int j=1;j<=19;j++)printf("%lld ",leaves[j]);
 printf("%lld\n",hits);
}
