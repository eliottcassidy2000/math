#include <array>
#include <iostream>
using namespace std;
using B=array<int,10>;
int H(B a,int n){int dp[1<<9][9]={};for(int i=0;i<n;i++)dp[1<<i][i]=1;const int full=(1<<n)-1;for(int s=1;s<=full;s++) for(int i=0;i<n;i++)if(auto v=dp[s][i])for(int r=(a[i]&full)&~s;r;r&=r-1){int z=r&-r;dp[s|z][__builtin_ctz(z)]+=v;}int h=0;for(int x:dp[full])h+=x;return h;}
B flip(B a,int i,int j){a[i]^=1<<j;a[j]^=1<<i;return a;}
B twin(B a,int n,int v){for(int i=0;i<n;i++)if(a[i]>>v&1)a[i]|=1<<n;a[v]|=1<<n;a[n]=a[v]^(1<<n);return a;}
bool cap(B a,int n,int v){int c=(1<<n)-1;c^=1<<v;bool any=false;for(int i=0;i<n;i++)if(a[v]>>i&1)for(int j=0;j<n;j++)if((a[i]>>j&1)&&(a[j]>>v&1)){c&=(1<<i)|(1<<j);any=true;}return !any||c;}
int main(int argc,char**argv){int n=argc>1?atoi(argv[1]):7;int K=argc>2?atoi(argv[2]):63;B base={};int a[28],b[28],f=0;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){base[i]|=1<<j;if(j>i+1)a[f]=i,b[f++]=j;}int candidate=0;for(int m=0;m<1<<f;m++){B A=base;for(int k=0;k<f;k++)if(m>>k&1) A=flip(A,a[k],b[k]);if(H(A,n)!=2*K-1)continue;candidate++;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){B C=flip(A,i,j);if(H(C,n)!=2*K+1)continue;for(int v=0;v<n;v++)if(v!=i&&v!=j&&cap(A,n,v)&&cap(C,n,v)&&H(twin(A,n,v),n+1)==4*K-1&&H(twin(C,n,v),n+1)==4*K+1){cout<<"hit "<<m<<" "<<i<<" "<<j<<" "<<v<<" ";for(int k=0;k<n;k++)cout<<A[k]<<" ";cout<<endl;return 0;}}}cout<<"none "<<candidate<<endl;}
