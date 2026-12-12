#include <thread>
#include <mutex>
#include<bits/stdc++.h>
using namespace std;
struct Scan {
 int n,F,G[16],b[16],f[16]; vector<int>T;
 long long considered=0,bad=0;
 bool choose(){
  int hole=0;
  for(int t:T){int hit=0;for(int v=t;v;v&=v-1)hit|=b[__builtin_ctz(v)]&t;if(!hit){hole=t;break;}}
  if(!hole)return true;
  for(int v=hole;v;v&=v-1){int i=__builtin_ctz(v);if(f[i]>=0)continue;
   for(int w=hole^(1<<i);w;w&=w-1){int j=__builtin_ctz(w);
    f[i]=j;b[i]^=1<<j;b[j]^=1<<i;
    bool ok=(b[i]&b[j])==0;
    for(int a=G[i]&~b[i];a&&ok;a&=a-1){int u=__builtin_ctz(a);if(f[u]<0)continue;
      ok=((G[j]>>u)&1)||((G[i]>>f[u])&1);
    }
    if(ok&&choose())return true;
    f[i]=-1;b[i]^=1<<j;b[j]^=1<<i;
   }
  }return false;
 }
 void test(){
  for(int i=1;i<n;i++)if(__builtin_popcount(G[i])<__builtin_popcount(G[i-1]))return;
  T.clear();
  for(int a=0;a<n;a++)for(int v=G[a]&~((1<<(a+1))-1);v;v&=v-1){
   int d=__builtin_ctz(v);
   for(int w=G[a]&G[d]&~((1<<(d+1))-1);w;w&=w-1){
    int e=__builtin_ctz(w); if(G[a]&G[d]&G[e])return;
    T.push_back((1<<a)|(1<<d)|(1<<e));
   }
  }
  considered++;fill(f,f+n,-1);fill(b,b+n,0);
  if(!choose()){bad++;if(bad<=10){cerr<<"bad:";for(int i=0;i<n;i++)cerr<<" "<<G[i];cerr<<endl;}}
 }
 void process(int j){
  if(j==n){test();return;}
  // Each subset of earlier neighbors defines the next column exactly once.
  for(int b=0;b<1<<j;b++){
   // Earlier neighbors that already exceed the maximum possible degree of this vertex cannot occur.
   for(int y=b;y;y&=y-1)G[__builtin_ctz(y)]|=1<<j;
   G[j]=b;
   process(j+1);
   for(int y=b;y;y&=y-1)G[__builtin_ctz(y)]^=1<<j;
  }
 }
};

struct Cannon{
 int n; int *adj; array<int,12> order{}; vector<vector<int>> cls;
 uint64_t best=~uint64_t(0);
 void rec(int j,int used){
  if(j==(int)cls.size()){
   uint64_t z=0,bit=1;
   for(int i=0;i<n;i++)for(int k=i+1;k<n;k++,bit<<=1)if(adj[order[i]]>>order[k]&1)z|=bit;
   best=min(best,z);return;
  }
  auto &v=cls[j];
  do{for(int i=0;i<(int)v.size();i++)order[used+i]=v[i];rec(j+1,used+v.size());}
  while(next_permutation(v.begin(),v.end()));
 }
 uint64_t run(){
  array<int,12> c{},c2{}; int oldK=1;
  for(int s=0;s<n;s++){
   array<pair<array<int,13>,int>,12> a{};
   for(int i=0;i<n;i++){
    a[i].second=i;a[i].first[0]=c[i];
    for(int j=adj[i];j;j&=j-1)a[i].first[1+c[__builtin_ctz(j)]]++;
   }
   sort(a.begin(),a.begin()+n);int d=0;
   for(int i=0;i<n;i++){
    if(i&&a[i].first!=a[i-1].first)d++;
    c2[a[i].second]=d;
   }
   c=c2;if(oldK==d+1)break; oldK=d+1;
  }
  cls.resize(oldK);for(int i=0;i<n;i++)cls[c[i]].push_back(i);
  rec(0,0);return best;
 }
};
bool join(int *a,int n){int F=(1<<n)-1,closed=1,ans=0;while(closed!=ans){ans=closed;for(int v=closed;v;v&=v-1)closed|=F^a[__builtin_ctz(v)];}return closed!=F;}
vector<int> tris(int *a,int n){vector<int> T;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(a[i]>>j&1)for(int k=j+1;k<n;k++)if((a[i]&a[j])>>k&1)T.push_back((1<<i)|(1<<j)|(1<<k));return T;}
void decode(Scan &s,int n,uint64_t mask){s.n=n;fill(s.G,s.G+n,0);for(int i=0;i<n;i++)for(int j=i+1;j<n;j++,mask>>=1)if(mask&1){s.G[i]|=1<<j;s.G[j]|=1<<i;}}

int main(int argc,char**argv){
 int threads=argc>1?atoi(argv[1]):6;unordered_set<uint64_t>A{0};Scan s{};
 for(int n=1;n<10;n++){
  unordered_set<uint64_t> nxt;uint64_t generated=0;
  for(auto z:A){
   decode(s,n,z);const auto T=tris(s.G,n);int maxd=0, maxmask=0;
   for(int i=0;i<n;i++)maxd=max(maxd,__builtin_popcount(s.G[i]));
   for(int i=0;i<n;i++)if(__builtin_popcount(s.G[i])==maxd)maxmask|=1<<i;
   for(int x=0;x<1<<n;x++){
    int d=__builtin_popcount(x);if(d<maxd||(d==maxd&&(x&maxmask)))continue;
    bool ok=true;for(int t:T)if((x&t)==t){ok=false;break;}if(!ok)continue;
    s.G[n]=x;for(int i=x;i;i&=i-1)s.G[__builtin_ctz(i)]|=1<<n;
    Cannon C{n+1,s.G};nxt.insert(C.run());generated++;
    for(int i=x;i;i&=i-1)s.G[__builtin_ctz(i)]^=1<<n;
   }
  }
  cout<<n+1<<" generated "<<generated<<" unique "<<nxt.size()<<endl;
  A.swap(nxt);
 }
 vector<uint64_t> V(A.begin(),A.end()); A.clear(); sort(V.begin(),V.end());
 atomic<size_t> cursor{0}; mutex lock;
 unordered_set<uint64_t> misses, join_misses;
 uint64_t generated=0,failed=0,after=0;
 auto work=[&]{
  Scan s{};const int n=10;
  for(;;){
   size_t L=cursor.fetch_add(4096);if(L>=V.size())return;
   size_t R=min(L+4096,V.size());uint64_t nw=0,nf=0,na=0; vector<pair<uint64_t,bool>> local;
   for(size_t k=L;k<R;k++){
    decode(s,n,V[k]);const auto T=tris(s.G,n);int maxd=0, maxmask=0;
    for(int i=0;i<n;i++)maxd=max(maxd,__builtin_popcount(s.G[i]));
    for(int i=0;i<n;i++)if(__builtin_popcount(s.G[i])==maxd)maxmask|=1<<i;
    s.T=T;fill(s.f,s.f+n+1,-1);fill(s.b,s.b+n+1,0);
    bool old=s.choose();int oldf[16],oldb[16];copy(s.f,s.f+n+1,oldf);copy(s.b,s.b+n+1,oldb);
    for(int x=0;x<1<<n;x++){
     int d=__builtin_popcount(x);if(d<maxd||(d==maxd&&(x&maxmask)))continue;
     bool ok=true;for(int t:T)if((x&t)==t){ok=false;break;}if(!ok)continue;
     s.G[n]=x;for(int i=x;i;i&=i-1)s.G[__builtin_ctz(i)]|=1<<n;
     nw++;
     if(old){
      s.n=n+1;s.T=T;
      for(int y=x;y;y&=y-1){int i=__builtin_ctz(y);int w=(y^(1<<i))&s.G[i];for(;w;w&=w-1)s.T.push_back((1<<n)|(1<<i)|(w&-w));}
      copy(oldf,oldf+n+1,s.f);copy(oldb,oldb+n+1,s.b);
      ok=s.choose();
      if(!ok){fill(s.f,s.f+n+1,-1);fill(s.b,s.b+n+1,0);ok=s.choose();}
     }else ok=false;
     if(!ok){
      nf++;bool j=join(s.G,n+1);if(!j)na++;
      Cannon C{n+1,s.G};local.emplace_back(C.run(),j);
     }
     for(int i=x;i;i&=i-1)s.G[__builtin_ctz(i)]^=1<<n;
    }
   }
   lock_guard<mutex> g(lock);
   generated+=nw;failed+=nf;after+=na;
   for(auto [m,j]:local)if(j)join_misses.insert(m);else if(misses.insert(m).second){decode(s,n+1,m);cout<<"bad 11:";for(int i=0;i<n+1;i++)cout<<" "<<s.G[i];cout<<endl;}
   cout<<"range "<<L<<" "<<R<<" generated "<<nw<<" rawfails "<<nf<<" after "<<na<<endl;
  }
 };
 vector<thread> th;for(int i=0;i<threads;i++)th.emplace_back(work);for(auto &x:th)x.join();
 cout<<"11 generated "<<generated<<" old "<<V.size()<<" labeled selector fails "<<failed<<" labeled after joins "<<after<<" unique selector fails "<<misses.size()+join_misses.size()<<" unique after joins "<<misses.size()<<endl;
}
