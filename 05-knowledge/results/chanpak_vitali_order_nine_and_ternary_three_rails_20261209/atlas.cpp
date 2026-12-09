// c++ -O3 -std=c++20 -fopenmp atlas.cpp -o atlas && ./atlas
#include <array>
#include <algorithm>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <set>
#include <unordered_set>
#include <vector>
using namespace std;
using U=uint64_t;using Rows=array<unsigned,10>;
Rows make(U c,int n){Rows a{};for(int j=1;j<n;j++)for(int i=0;i<j;i++){if((c>>(j*(j-1)/2+i))&1)a[i]|=1u<<j;else a[j]|=1u<<i;}return a;}
U canon(Rows a,int n) {
 array<int,10> c{},p{};array<U,10> key{};
 int num=1;
 for(;;){array<unsigned,10> cells{};for(int i=0;i<n;i++)cells[c[i]]|=1u<<i;
  for(int i=0;i<n;i++){key[i]=c[i];for(int j=0;j<num;j++)key[i]=(key[i]<<4)|popcount(a[i]&cells[j]);p[i]=i;}
  sort(p.begin(),p.begin()+n,[&](int i,int j){if(key[i]!=key[j])return key[i]<key[j];return i<j;});
  int k=0;for(int i=0;i<n;i++){if(i&&key[p[i-1]]!=key[p[i]])k++;c[p[i]]=k;}
  if(k+1==num)break;num=k+1;
 }
 array<int,10> ends{};for(int i=0;i<n;i++)ends[i]=i+1;for(int i=n-2;i>=0;i--)if(c[p[i]]==c[p[i+1]])ends[i]=ends[i+1];
 U best=~0ull;
 auto go=[&](auto&& self,int i,U value)->void {
  if(value>=best)return;if(i==n){best=value;return;}
  for(int j=i;j<ends[i];j++){swap(p[i],p[j]);U w=value;for(int t=0;t<i;t++)w|=U((a[p[t]]>>p[i])&1)<<(i*(i-1)/2+t);
   self(self,i+1,w);swap(p[i],p[j]);}
 };go(go,0,0);return best;
}
bool strong(Rows a,int n){unsigned f=(1u<<n)-1;
 for(int i=0;i<n;i++){unsigned q=1u<<i,seen=q;while(q){auto j=countr_zero(q);q&=q-1;auto add=a[j]&~seen;q|=add;seen|=add;}if(seen!=f)return false;}return true;
}
int dp(Rows a,int n){int f=(1<<n)-1,D[512][9]={};for(int i=0;i<n;i++)D[1<<i][i]=1;
 int s=0;for(int x=1;x<=f;x++)for(unsigned y=x;y;y&=y-1){int j=countr_zero(y),v=D[x][j];
  if(v&&x==f)s+=v;for(unsigned z=a[j]&~x;z;z&=z-1){int k=countr_zero(z); D[x|(1<<k)][k]+=v;}}
 return s;
}
struct Ledger{int n,H,S;array<int,5> key;};
Ledger ledger(Rows a,int n){int F=(1<<n)-1,C[10]={},penta[512]={};vector<int> tri;
 auto walk=[&](auto&& self,int root,int v,unsigned rem,int mask,int l)->void{
  if(l>=3&&l%2&&(a[v]>>root&1)){C[l]++;if(l==3)tri.push_back(mask);if(l==5)penta[mask]++;}
  for(unsigned r=rem&a[v];r;r&=r-1){int j=countr_zero(r);self(self,root,j,rem^(1u<<j),mask|(1<<j),l+1);}
 };for(int r=0;r<n;r++)walk(walk,r,r,F&~((1u<<(r+1))-1),1<<r,1);
 int p=0,q=0,t=0;bool istri[512]={};for(int x:tri)istri[x]=true;
 for(auto i=0u;i<tri.size();i++){
  auto x=tri[i];for(auto j=i+1;j<tri.size();j++){auto y=tri[j];if(x&y)continue;p++;if(n==9&&istri[F^(x|y)])t++;}
  if(n>=8){const int r=F^x;for(int m=r;m;m=(m-1)&r)q+=penta[m];}
 }
 assert(t%3==0);t/=3;
 int H=1+2*(C[3]+C[5]+C[7]+C[9])+4*(p+q)+8*t;
 bool five=n>=8;
 int S=1+2*(C[3]+(five?C[5]:0))+4*(p+(five?q:0))+8*t;
 return {n,H,S,{C[3],five?C[5]:0,p,five?q:0,t}};
}
int main(){
 vector<U>A{0};int want[10]={1,1,1,2,4,12,56,456,6880,191536}; 
 for(int n=2;n<=9;n++){
  unordered_set<U>P;for(U u:A)for(U d=0;d<(1ull<<(n-1));d++){auto key=u|(d<<((n-1)*(n-2)/2));P.insert(canon(make(key,n),n));}
  assert((int)P.size()==want[n]);A=vector<U>(P.begin(),P.end());sort(A.begin(),A.end());cerr<<n<<" reps "<<A.size()<<"\n";
  if(n<7)continue;
  vector<Ledger> res(A.size());
  #pragma omp parallel for schedule(dynamic,128)
  for(size_t i=0;i<A.size();i++){auto a=make(A[i],n);if(!strong(a,n))continue;res[i]=ledger(a,n);if(i%199==0)assert(res[i].H==dp(a,n));}
  for(size_t i=0;i<A.size();i++){const auto z=res[i];if(!z.n)continue;cout<<z.n<<" "<<z.H<<" "<<z.S;for(int k:z.key)cout<<" "<<k;cout<<" "<<A[i]<<"\n";}
 }
}
