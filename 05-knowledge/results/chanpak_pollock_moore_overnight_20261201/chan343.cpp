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
 const B witness={326,164,504,499,483,449,386,257,2};
 assert(direct(witness)==343);
 assert(direct(flip(witness,1,6))==329);
 assert(direct(flip(flip(witness,1,6),0,2))==161);
 const array<B,3> boards={witness,flip(witness,1,6),flip(flip(witness,1,6),0,2)};
 const int slopes[]={80,77,33}, offsets[]={23,21,29};
 for(int j=0;j<3;j++){
  assert((boards[j][3]&~24)==(boards[j][4]&~24));
  for(int i=0;i<9;i++)if(i!=3&&i!=4)
   assert(bool(boards[j][i]&24)==(i==2));
  for(int k=1;k<=5;k++)assert(H(inflate(boards[j],k))==slopes[j]*(1<<k)+offsets[j]);
 }
 const int classCount[]={1,1,6,35,353,3017,2727,1236,260,0};
 const int hitNone[]={0,0,0,0,0,12,55,16,8,0};

 map<U,int> cur{{1,3}};
 for(int n=3;n<=12;n++){
  assert(cur.size()==size_t(classCount[n-3]));
  map<U,int> nxt;array<int,4> hist{};int shared=0, deletion=0, detour=0;
  for(auto [c,h]:cur){
   B a=decode(n,c);assert(H(a)==h);
   if(h==343){vector<pair<int,int>> p,q;
    for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
     int z=H(flip(a,i,j));if(z==161)p.push_back({i,j});if(z==329)q.push_back({i,j});
    }
    hist[!p.empty()+2*!q.empty()]++;
    for(int i=0;i<n;i++)if(H(erase(a,i))==161){if(!deletion){cout<<"DELETE "<<n<<" ";print(a);cout<<" remove "<<i<<endl;}deletion++;}
    for(auto [i,j]:q) {
     B d=flip(a,i,j);
     for(int x=0;x<n;x++)for(int y=x+1;y<n;y++)if(H(flip(d,x,y))==161){
      if(!detour){cout<<"DETOUR "<<n<<" ";print(a);cout<<" via "<<i<<","<<j<<" then "<<x<<","<<y<<endl;}
      detour++;
     }
    }
    if(!p.empty()&&!q.empty()){
     cout<<"WITNESS n="<<n<<" mask="<<c<<" rows=";print(a);
     for(auto [i,j]:p)for(auto [u,v]:q) if(i==u||i==v||j==u||j==v){shared++;cout<<" marks="<<i<<","<<j<<" / "<<u<<","<<v;}
     cout<<endl;
    }
   } else if(n<12) {
    auto r=cuts(a);for(int m=1;m<int(r.size())-1;m++)if(r[m]<=343){B d=add(a,m);auto z=code(d);auto [it,inserted]=nxt.emplace(z,r[m]);assert(it->second==r[m]);}
   }
  }
  assert((hist==array<int,4>{hitNone[n-3],0,n==9?12:0,0}));
  assert(deletion==0 && detour==(n==9?4:0));
  cout<<"n="<<n<<" classes="<<cur.size()<<" hit=";for(int x:hist)cout<<x<<"/";cout<<" shared-pivot="<<shared<<" deletions="<<deletion<<" detours="<<detour<<endl;
  cur.swap(nxt);
 }
}
