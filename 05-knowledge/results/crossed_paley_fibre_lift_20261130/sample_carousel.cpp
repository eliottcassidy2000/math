#include <array>
#include <iostream>
#include <random>
using namespace std;
int H(const array<int,12>& a,int n){
  unsigned dp[1<<11][11]={}; unsigned h=0; int all=(1<<n)-1;
  for(int i=0;i<n;i++)dp[1<<i][i]=1;
  for(int m=1;m<all;m++)for(int q=m;q;q&=q-1){
    int i=__builtin_ctz(q);auto v=dp[m][i];if(!v)continue;
    for(int r=a[i]&~m;r;r&=r-1){int j=__builtin_ctz(r);dp[m|(1<<j)][j]+=v;}
  }
  for(int i=0;i<n;i++)h+=dp[all][i];return h;
}
int main(){
 mt19937 gen(25451);
 for(int rep=0;rep<1000000;rep++){
   int n=rep%10==0?10:9,x=n-1,k=1+gen()%(x-1);
   array<int,12>a{};
   for(int i=0;i<k;i++)a[x]|=1<<i;
   for(int i=k;i<x;i++)a[i]|=1<<x;
   for(int i=0;i<x;i++)for(int j=i+1;j<x;j++){
       bool up;
       if(i<k&&j>=k) up=i==0&&gen()%5!=0;
       else up=(gen()%(rep%3==0?2:5)!=0);
       if(up)a[i]|=1<<j;else a[j]|=1<<i;
   }
   if(H(a,n)!=309)continue;
   auto f=a;f[n]=f[x];f[x]|=1<<n;for(int i=k;i<x;i++)f[i]|=1<<n;
   if(H(f,n+1)!=827)continue;
   cout<<rep<<" n "<<n<<" root "<<x<<" rows";for(int i=0;i<n;i++)cout<<" "<<a[i];cout<<endl;return 0;
 }
 cout<<"no hit"<<endl;
}
