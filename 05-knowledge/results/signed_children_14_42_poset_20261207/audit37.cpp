#include <cstdio>
#include <algorithm>
#include <array>
#include <map>
#include <set>
using namespace std;
int odd(int q){while(q%2==0)q/=2;return q;}
int main(){map<int,set<int>>port, pre;
for(int n:{6,7}){
 int E=n*(n-1)/2, N=1<<n;
 for(int t=0;t<(1<<E);t++){
  int r[7]={}, k=0;
  for(int j=1;j<n;j++)for(int i=0;i<j;i++,k++)if(t>>k&1)r[i]|=1<<j;else r[j]|=1<<i;
  bool full=true;for(int i=0;i<n;i++)if(!r[i]||__builtin_popcount((unsigned)r[i])==n-1){full=false;break;}if(!full)continue;int reach=1;for(int k=0;k<n;k++){int add=reach;for(int j=0;j<n;j++)if(reach>>j&1)add|=r[j];reach=add;}if(reach!=N-1)continue;reach=1;
  for(int k=0;k<n;k++){int add=reach;for(int j=0;j<n;j++)if(r[j]&reach)add|=1<<j;reach=add;}if(reach!=N-1)continue;
  int d[128][7]={};for(int j=0;j<n;j++)d[1<<j][j]=1;
  for(int m=1;m<N;m++)for(int j=0;j<n;j++)if(d[m][j])for(int bit=r[j]&~m;bit;bit&=bit-1)d[m|(bit&-bit)][__builtin_ctz(bit)]+=d[m][j];
  int h=0;for(int j=0;j<n;j++)h+=d[N-1][j];if(h!=37)continue;
  int p[7]={0,1,2,3,4,5,6},b[7]={},one=0;do{int bad=0,last=0;for(int j=1;j<n;j++)if(!(r[p[j-1]]>>p[j]&1)){if(++bad==2)break;last=p[j];}if(bad==1){b[last]++;one++;}}while(next_permutation(p,p+n));
  for(int j=0;j<n;j++){int R=h+b[j];port[n].insert(odd(R));if(odd(R)==21){printf("CORE %d %d :",R,j);for(int i=0;i<n;i++)printf(" %d",r[i]);puts("");return 0;}}
  const int U=(n+1)*h+one;pre[n].insert(odd(U));if(odd(U)==21){printf("PREFIX %d :",U);for(int i=0;i<n;i++)printf(" %d",r[i]);puts("");return 0;}
 }
 printf("n %d: port",n);for(int v:port[n])printf(" %d",v);printf("; prefix");for(int v:pre[n])printf(" %d",v);puts("");fflush(stdout);
}
}
