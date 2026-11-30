#include <array>
#include <iostream>
#include <vector>
#include <cassert>
using namespace std;
const int p=11;
int n,q;
array<int,6> f{},w{};
int mod(int a){a%=p;return a<0?a+p:a;}
int mul(int a,int b){
  int c[11]={},A[6]={},B[6]={};
  for(int i=0;i<n;i++){A[i]=a%p;B[i]=b%p;a/=p;b/=p;}
  for(int i=0;i<n;i++)for(int j=0;j<n;j++)c[i+j]+=A[i]*B[j];
  for(int i=2*n-2;i>=n;i--)for(int j=0;j<n;j++)c[i-n+j]-=mod(c[i])*f[j];
  int r=0;for(int i=0;i<n;i++)r+=mod(c[i])*w[i];return r;
}
int pw(int a,int z){int r=1;for(;z;z/=2,a=mul(a,a))if(z%2)r=mul(r,a);return r;}
int add(int a,int b){int r=0;for(int j=0;j<n;j++,a/=p,b/=p)r+=((a%p+b%p)%p)*w[j];return r;}
int con(int a,int c){return a/p*p+mod(a%p+c);}
int main(){
const array<array<int,6>,7> F{{{},{},{1},{4,1},{2,1},{2},{2,1}}};
for(n=1;n<=6;n++){
 f=F[n];q=1;for(int j=0;j<n;j++){w[j]=q;q*=p;}
 vector<int> factors;int h=q-1;
 for(int j=2;j*j<=h;j++)if(h%j==0){factors.push_back(j);while(h%j==0)h/=j;} if(h>1)factors.push_back(h);
 int g=1;for(;g<q;g++){
   bool ok=true;for(int j:factors)if(pw(g,(q-1)/j)==1){ok=false;break;} if(ok)break;
 }
 assert(g<q);
 vector<int> L(q,-1),P(q-1);
 for(int i=0,x=1;i<q-1;i++,x=mul(x,g)){assert(L[x]==-1);L[x]=i;P[i]=x;}
 auto cm=[&](int a,int b){return a==0||b==0?0:P[(L[a]+L[b])%(q-1)];};
 auto ch=[&](int a){return a==0?0:(L[a]%2?-1:1);};
 const int a[]={7,14,21},b[]={8,-13,-13};int s[]={-1,-1,-1};
 for(int x=0;x<q;x++){
   int y=cm(x,x),z=cm(y,y);
   int v=ch(con(z,1))*ch(con(add(z,cm(5,y)),1))*ch(con(add(z,cm(6,y)),1));
   if(v)for(int j=0;j<3;j++)s[j]-=v*ch(con(add(y,cm(mod(a[j]),x)),b[j]));
 }
 cout<<n<<" "<<s[0]<<" "<<s[1]<<" "<<s[2]<<endl;
}
}