#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <set>
#include <map>
#include <vector>
using namespace std;
using B=vector<int>;
int H(const B&a){int n=a.size(), f=(1<<n)-1;vector<int>d((f+1)*n);for(int i=0;i<n;i++)d[(1<<i)*n+i]=1;
for(int s=1;s<f;s++)for(int i=0;i<n;i++)if(int z=d[s*n+i]) for(int e=a[i]&~s;e;e&=e-1){int b=e&-e;d[(s|b)*n+__builtin_ctz(b)]+=z;}
int ans=0;for(int i=0;i<n;i++)ans+=d[f*n+i];return ans;}
B add(B a,int m){int n=a.size();for(int i=0;i<n;i++) if(!(m>>i&1))a[i]|=1<<n;a.push_back(m);return a;}
B flip(B a,int i,int j){a[i]^=1<<j;a[j]^=1<<i;return a;}
vector<int> cuts(const B&a){
 int n=a.size(),f=(1<<n)-1;vector<int> h(f+1),w(n*n),d((f+1)*n),r(f+1);
 h[0]=1;for(int i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(int s=1;s<=f;s++)for(int i=0;i<n;i++) if(int z=d[s*n+i]){h[s]+=z;for(int e=a[i]&~s;e;e&=e-1){int b=e&-e;d[(s|b)*n+__builtin_ctz(b)]+=z;}}
 for(int i=0;i<n;i++){
  fill(d.begin(),d.end(),0);d[(1<<i)*n+i]=1;
  for(int s=1;s<=f;s++)if(s>>i&1)for(int j=0;j<n;j++)if(int z=d[s*n+j]){
   if(!__builtin_parity(s))w[i*n+j]+=z*h[f^s];
   for(int e=a[j]&~s;e;e&=e-1){int b=e&-e;d[(s|b)*n+__builtin_ctz(b)]+=z;}
  }
 }
 for(int m=0;m<=f;m++) {int t=h[f];for(int i=0;i<n;i++)if(m>>i&1)for(int j=0;j<n;j++)if(!(m>>j&1))t+=2*w[i*n+j];r[m]=t;}return r;
}
using U=uint64_t;
U code(const B&a){int n=a.size(), f=(1<<n)-1;int p[12],b[12][12]{};
 int k=0;for(int i=0;i<n;i++)for(int j=i+2;j<n;j++)b[i][j]=k++;
 U best=~U(0);
 auto visit=[&](auto&&self,int s,int len,U m)->void{
  if(m>=best)return;
  if(s==f){best=m;return;}
  for(int e=(len?a[p[len-1]]:f)&~s;e;e&=e-1){
   int x=__builtin_ctz(e),bit=1<<x;U t=m;
   for(int i=0;i+1<len;i++)if(a[x]>>p[i]&1)t|=U(1)<<b[i][len];
   p[len]=x;self(self,s|bit,len+1,t);
  }
 };
 visit(visit,0,0,0);return best;
}
B decode(int n,U c){B a(n);int k=0;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(j!=i+1 && (c>>k++&1))a[j]|=1<<i;else a[i]|=1<<j;return a;}
B erase(const B&a,int q){
 B b;int low=(1<<q)-1;
 for(int i=0;i<int(a.size());i++) if(i!=q)b.push_back((a[i]&low)|((a[i]>>(q+1))<<q));
 return b;
}
void print(const B&a){cout<<"[";for(auto x:a)cout<<x<<",";cout<<"]";}
int direct(const B&a){int f=(1<<a.size())-1;auto rec=[&](auto&&self,int mask,int j)->int{
 if(mask==f)return 1;
 int h=0;for(int b=a[j]&~mask;b;b&=b-1){int k=b&-b;h+=self(self,mask|k,__builtin_ctz(k));}
 return h;
};int h=0;for(int i=0;i<int(a.size());i++)h+=rec(rec,1<<i,i);return h;}
B inflate(const B&a,int k){
 B ids={0,1,2};for(int i=0;i<k;i++)ids.push_back(3);
 for(int i=5;i<9;i++)ids.push_back(i);
 B b(ids.size());
 for(int i=0;i<int(b.size());i++)for(int j=0;j<int(b.size());j++)
  if(ids[i]==ids[j]?i<j:(a[ids[i]]>>ids[j]&1))b[i]|=1<<j;
 return b;
}
int main(){
 vector<int> P={3,5,11,13,17,19,23,29,31,37,41,43,47,53};
 map<int,array<int,3>> t;for(int p:P)t[7*p]={};
 map<U,int> cur{{1,3}};vector<int> sizes;
 for(int n=3;n<=12;n++){
  sizes.push_back(cur.size());map<U,int> nxt;
  for(auto [key,h]:cur){
   B a=decode(n,key);assert(H(a)==h);
   if(t.count(h)){auto &q=t[h];q[0]++;
    for(int i=0;i<n;i++){q[1]+=(H(erase(a,i))==h/7);
     for(int j=i+1;j<n;j++)q[2]+=(H(flip(a,i,j))==h/7);}}
   if(n<12&&h<371){auto w=cuts(a);
    for(int m=1;m<int(w.size())-1;m++)if(w[m]<=371){
     auto [it,ok]=nxt.emplace(code(add(a,m)),w[m]);assert(it->second==w[m]);}}
  }cur.swap(nxt);
 }
 assert((sizes==vector<int>{1,1,6,35,353,3480,3368,1675,398,0}));
 const int core[]={0,2,16,29,20,31,19,48,45,59,83,80,103,111}, del[]={0,2,0,8,0,2,2,12,4,14,8,2,2,10};
 for(int i=0;i<int(P.size());i++){
  assert((t[7*P[i]]==array<int,3>{core[i],del[i],0}));
  cout<<P[i]<<" "<<core[i]<<" "<<del[i]<<" 0\n";
 }
 B a={62,44,120,112,98,64,3}, b={126,116,248,242,224,192,128,3};
 assert(H(a)==77&&H(b)==119);
 assert(H(flip(a,0,6))==19&&H(flip(flip(a,0,6),5,6))==11);
 assert(H(flip(b,0,7))==27&&H(flip(flip(b,0,7),2,3))==17);
 assert(H(erase(a,0))==19&&H(erase(erase(a,0),4))==11);
 assert(H(erase(b,0))==27&&H(erase(erase(b,0),2))==17);
}
