#include <algorithm>
#include <bit>
#include <array>
#include <cstdint>
#include <functional>
#include <iostream>
#include <map>
#include <numeric>
#include <unordered_map>
#include <vector>
using namespace std;
int mod=27,k, labels[20],mu[20],e1[20],e2[20]; unsigned avoid[20],has[20];
long long L=1, seen=0; vector<vector<int>> types;vector<long long> den;
using U=unsigned __int128;
struct Hash {size_t operator()(U x) const {auto a=uint64_t(x), b=uint64_t(x>>64);return a^(b+0x9e3779b97f4a7c15ULL+(a<<6)+(a>>2));}};
unordered_map<U,int,Hash> raw,can;
int nb(int n){return n<=7?5:4;}
int m(int a){return (a%mod+mod)%mod;}
void consume(int n,int w){
 int D[16]{},A[16][16]{};for(int z=0;z<k;z++){int a=labels[e1[z]],b=labels[e2[z]];if(a==b)return;A[a][b]++;A[b][a]++;D[a]++;D[b]++;if(a>b)w=-w;}
 unsigned mask=(1u<<n)-1;
 while(popcount(mask)>1){
  int x=-1;unsigned reach=mask&-mask,last=0;
  for(unsigned u=mask;u;u&=u-1){int i=countr_zero(u);if(D[i]<=1)return;if(D[i]==2)x=i;}
  while(reach!=last){unsigned Q=reach^last;last=reach;for(;Q;Q&=Q-1){int i=countr_zero(Q);for(unsigned u=(mask^reach);u;u&=u-1){int j=countr_zero(u);if(A[i][j])reach|=1u<<j;}}}
  if(reach!=mask)return;
  if(x<0)break;
  int h[2],t=0;for(unsigned q=mask;q;q&=q-1){int y=countr_zero(q);for(int z=0;z<A[x][y];z++)h[t++]=y;}
  w=m(w*3*(h[0]<x?1:-1)*(x<h[1]?1:-1));if(!w)return;
  for(int y:h){D[y]--;A[x][y]--;A[y][x]--;}
  mask^=1u<<x;
 }
 int nlive=popcount(mask);if(nlive>7)return; int bits=nb(nlive); U key=0;for(unsigned u=mask;u;u&=u-1){int i=countr_zero(u);for(unsigned q=u&(u-1);q;q&=q-1){int j=countr_zero(q);key=(key<<bits)|A[i][j];}}
 key|=U(nlive)<<124;
 raw[key]=m(raw[key]+w);seen++;
}
void go(int i,int n,int w,int one){
 const int v=w%9==0?2:w%3==0?1:0, lim=2-v;
 if(one>k-i+lim || n>7+lim)return;
 if(i==k){if(n-one<=7)consume(n,w);return;}
 for(int j=0;j<=n;j++){if(has[j]&avoid[i])continue;int f=j<n?-mu[j]:1,v=m(f*w);if(!v)continue;
  const int d=mu[j]==0?1:mu[j]==1?-1:0; labels[i]=j;mu[j]++;has[j]|=1u<<i;go(i+1,max(n,j+1),v,one+d);has[j]^=1u<<i;mu[j]--;}
}
int main(int argc,char**argv){
 k=argc>1?atoi(argv[1]):12;if(k<8||k>16||k%2)return 1;mod=k>=12?27:9;
 vector<int> t;function<void(int,int)> part=[&](int n,int b){if(!n){types.push_back(t);return;}for(int j=b;j<=n;j+=2){t.push_back(j);part(n-j,j);t.pop_back();}};part(k,2);
 for(auto&t:types){long long z=1;int f[20]{};for(int j:t){z*=j;z*=++f[j];}den.push_back(z);L=lcm(L,z);}
 int wanted=argc>2?atoi(argv[2]):-1;
 for(size_t h=0;h<types.size();h++){if(wanted>=0&&size_t(wanted)!=h)continue;int i=0,j=0;fill(avoid,avoid+20,0);for(int a:types[h]){for(int r=0;r<a;r++){
  int u=i+r,v=i+(r+1)%a;e1[j]=u;e2[j++]=v;avoid[max(u,v)]|=1u<<min(u,v);
 }i+=a;}
 mu[0]=1;has[0]=1;go(1,1,m(L/den[h]),1);
 }

 for(auto [key,w]:raw)if(w){
  const int n=key>>124, bits=nb(n), mask=(1<<bits)-1;
  int A[9][9]{}; U u=key&((U(1)<<124)-1);
  for(int i=n-2;i>=0;i--)for(int j=n-1;j>i;j--){A[i][j]=A[j][i]=u&mask;u>>=bits;}
  uint64_t sig[9]{}, sorted[9]{};
  for(int i=0;i<n;i++){array<int,9> d{};copy_n(A[i],n,d.begin());sort(d.begin(),d.begin()+n);for(int j=0;j<n;j++)sig[i]=(sig[i]<<5)|d[j];sorted[i]=sig[i];}
  sort(sorted,sorted+n);
  U best=~U(0);int sign=0,p[9]{};
  auto order=[&](auto&& self,int i,unsigned used)->void{
   if(i==n){
    U val=0; int s=1;
    for(int a=0;a<n;a++)for(int b=a+1;b<n;b++){const int z=A[p[a]][p[b]];val=(val<<bits)|z;if(p[a]>p[b]&&(z&1))s=-s;}
    if(val<best){best=val;sign=s;}else if(val==best&&sign!=s)sign=0;return;
   }
   for(int j=0;j<n;j++)if(!(used>>j&1)&&sig[j]==sorted[i]){p[i]=j;self(self,i+1,used|1u<<j);}
  };
  order(order,0,0);
  if(sign){best|=U(n)<<124;can[best]=m(can[best]+sign*w);}
 }
 cerr<<"k "<<k<<" mod "<<mod<<" L "<<L<<" seen "<<seen<<" raw "<<raw.size()<<"\n";
 map<U,int> out(can.begin(),can.end());for(auto [key,w]:out)if(w){int n=key>>124,bits=nb(n);string s;for(int i=0;i<n*(n-1)/2;i++)s+=char('a'+((key>>(bits*i))&((1<<bits)-1)));reverse(s.begin(),s.end());cout<<n<<" "<<s<<" "<<w<<"\n";}
}
