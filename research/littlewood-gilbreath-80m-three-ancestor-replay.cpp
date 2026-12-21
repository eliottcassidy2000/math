#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <string>
#include <numeric>
#include <vector>
using namespace std;
constexpr int N=4692519, X=80420113;
using W=uint64_t;
vector<W> source(){
 vector<uint8_t> s((X>>1)+1),e(N); s[0]=1;
 for(int p=3;p*p<=X;p+=2)if(!s[p>>1])
  for(int b=p*p;b<=X;b+=2*p)s[b>>1]=1;
 int k=N,prev=3,mg=0,base=0; constexpr int d=N+2779;
 for(int p=5;p<=X;p+=2)if(!s[p>>1]){
  const int g=(p-prev)/2;mg=max(mg,g);const int i=N-k;if((i&d)==i)base^=g&1;e[--k]=g&1;prev=p;
 }
 assert(!k&&prev==X&&mg==110&&base==1);
 for(int h=1;h<N;h*=2)for(int i=0;i<N;i+=2*h)
  for(int j=i+h;j<min(N,i+2*h);j++)e[j]^=e[j-h];
 vector<W>a((N+63)/64);
 for(int i=0;i<N;++i)a[i>>6]|=W(e[i])<<(i&63);
 return a;
}
void nextlane(vector<W>&a,int end){
 W carry=0;
 for(int i=0;i<(end+63)/64;i++){
  W p=a[i];
  for(int s=1;s<64;s*=2)p^=p<<s;
  a[i]=(p<<1)^((W(0)-carry));
  carry^=p>>63;
 }
}
struct Layer{int mask,half;bool free;vector<int>a,b;};
struct Work{vector<Layer>L;int R=1,f;
 Work(int j):f(j){
  while(R<j)R*=2;
  for(int n=R;n>1;n>>=1){L.push_back({n-1,n/2,f>n/2,vector<int>(n),vector<int>(n)});if(f>n/2)f-=n/2;}
  L.push_back({0,0,false,vector<int>(1),vector<int>(1)});
 }
 int finish(const vector<W>&v,int j,int t,int need,int end){
  if(j==0){while(need&&t<end){need-=(v[t>>6]>>(t&63))&1;t++;}return need?end+1:t;}
  for(auto &z:L){fill(z.a.begin(),z.a.end(),0);fill(z.b.begin(),z.b.end(),0);}
  auto& bottom=L.front();const auto& top=L.back();
  while(t<end){
   const int r=t&(R-1),bit=(v[t>>6]>>(t&63))&1;t++;
   if(bit)bottom.a[r]++;else bottom.b[r]++;
   for(size_t k=0;k+1<L.size();k++){
    auto &z=L[k],&u=L[k+1];const int p=r&(z.half-1),q=p+z.half;
    int na=z.a[p]+z.a[q],nb=z.b[p]+z.b[q];
    if(z.free){na=min(na,nb);nb=min(z.a[p]+z.b[q],z.b[p]+z.a[q]);}
    if(na==u.a[p]&&nb==u.b[p])break;
    u.a[p]=na;u.b[p]=nb;
   }
   if((f?min(top.a[0],top.b[0]):top.a[0])>=need)return t;
  }
  return end+1;
 }
};
vector<int> run(vector<W> tape,const vector<int>& quotas,int end=N){
 assert(accumulate(quotas.begin(),quotas.end(),0)==8191);
 vector<int> prev(quotas.size(),16),out;
 for(int j=0;j<4096;j++){
  Work w(j);int t=16;
  for(size_t l=0;l<quotas.size()&&t<=end;l++){
   t=w.finish(tape,j,max(t,prev[l]),quotas[l],end);prev[l]=t;
  }
  if(t>end)break;
  out.push_back(t);nextlane(tape,end);
 }
 return out;
}

struct Suffix {
 struct L { int n, half; bool split; vector<int>a,b; };
 vector<L> lev;
 int R=1, free1;
 Suffix(int j):free1(j){ while(R<j)R*=2;for(int n=R;n>1;n/=2){lev.push_back({n,n/2,free1>n/2,vector<int>(n),vector<int>(n)});if(free1>n/2)free1-=n/2;}lev.push_back({1,0,false,vector<int>(1),vector<int>(1)});}

 bool allzero(const vector<W>& tape,int lo,int u){
  vector<int> live(1),next;
  const auto &top=lev.back();
  live[0]=free1?(top.a[0]<=top.b[0]?1:0)|(top.b[0]<=top.a[0]?2:0):1;
  for(int k=(int)lev.size()-2;k>=0;k--){
   auto &z=lev[k];next.assign(z.n,0);
   for(int i=0;i<z.half;i++)for(int v=0;v<2;v++)if(live[i]&(1<<v)){
    int p=i+z.half;
    if(!z.split)next[i]|=1<<v,next[p]|=1<<v;
    else{
     int a=z.a[i]+(v?z.b[p]:z.a[p]),b=z.b[i]+(v?z.a[p]:z.b[p]);
     if(a<=b)next[i]|=1,next[p]|=1<<v;
     if(b<=a)next[i]|=2,next[p]|=1<<(1^v);
    }
   }
   live.swap(next);
  }
  for(int t=lo;t<u;t++){int x=(tape[t>>6]>>(t&63))&1;if(live[t&(R-1)] & (1<<(1^x)))return false;}
  return true;
 }

 vector<pair<int,int>> events;
 int cap(const vector<int>& P,const vector<int>& H,int r) {
   int p=int(upper_bound(P.begin(),P.end(),r)-P.begin())-1;
   return p<0?H[0]:H[p];
 }
 void make(const vector<int>& A,const vector<int>& T,const vector<int>& K,const vector<int>& H) {
   vector<int> ticks=A;ticks.insert(ticks.end(),T.begin(),T.end());ticks.insert(ticks.end(),K.begin(),K.end());
   sort(ticks.begin(),ticks.end());ticks.erase(unique(ticks.begin(),ticks.end()),ticks.end());
   for (int d:ticks)if(d>16&&d<=N) {
     int r=d-1,a=cap(A,H,r),b=cap(T,H,r),k=cap(K,H,r);
     int after=min({cap(A,H,d),cap(T,H,d),(cap(A,H,d)+cap(K,H,d))/2});
     int before=min({a,b,(a+k)/2});
     if(after<before)events.push_back({d+2,before});
   }
 }
 int bound3(const vector<W>& tape,int j,const vector<int>& A,const vector<int>& T,const vector<int>& K,const vector<int>& H,int t) {
  if(t<=16)return H[0];
  int maxh=cap(A,H,t-1);
  if(t>=18)maxh=max(maxh,min(cap(A,H,t-2),cap(T,H,t-2)));
  if(t>=19) {
    int r=t-3,a=cap(A,H,r),b=cap(T,H,r),k=cap(K,H,r);
    maxh=max(maxh,min({a,b,(a+k)/2}));
  }
  int i=int(upper_bound(events.begin(),events.end(),make_pair(t,int(1000000)))-events.begin())-1;
  int u=t;
  for(;u>max(16,t-j);--u)
   while(i>=0&&events[i].first==u){maxh=max(maxh,events[i].second);--i;}
  if(maxh==H[0] || u==16)return H[0];
  for(auto &a:lev){fill(a.a.begin(),a.a.end(),0);fill(a.b.begin(),a.b.end(),0);}
  auto &base=lev[0];
  for(int r=t;r>u;){--r;int bit=(tape[r>>6]>>(r&63))&1;(bit?base.a:base.b)[r&(R-1)]++;}
  for(int k=0;k+1<(int)lev.size();k++){
   auto &a=lev[k],&z=lev[k+1];for(int i=0;i<a.half;i++){
    int p=i+a.half,c=a.a[i]+a.a[p],d=a.b[i]+a.b[p];
    if(a.split)z.a[i]=min(c,d),z.b[i]=min(a.a[i]+a.b[p],a.b[i]+a.a[p]);
    else z.a[i]=c,z.b[i]=d;
   }
  }
  auto &last=lev.back();
  for(int r=u;r>=16;r--){
   int cost=free1?min(last.a[0],last.b[0]):last.a[0];
   if(cost>=H[0]-maxh)return maxh;
   while(i>=0&&events[i].first==r){maxh=max(maxh,events[i].second-cost);--i;}
   if(r==16)return max(maxh,H[0]-cost);
   const int lane=(r-1)&(R-1);int bit=(tape[(r-1)>>6]>>((r-1)&63))&1;
   (bit?base.a:base.b)[lane]++;
   for(int k=0;k+1<(int)lev.size();k++){
    auto &a=lev[k],&z=lev[k+1];int l=lane&(a.half-1),p=l+a.half;
    int c=a.a[l]+a.a[p],d=a.b[l]+a.b[p],x=c,y=d;
    if(a.split)x=min(c,d),y=min(a.a[l]+a.b[p],a.b[l]+a.a[p]);
    if(x==z.a[l]&&y==z.b[l])break;
    z.a[l]=x;z.b[l]=y;
   }
  }
  return maxh;
 }

 int bound(const vector<W>& tape,int j,const vector<int>& A,const vector<int>& T,const vector<int>& H,int t) {
  if(t<=16)return H[0];
  int a=upper_bound(A.begin(),A.end(),t-1)-A.begin()-1;
  int m=upper_bound(T.begin(),T.end(),t-2)-T.begin()-1;
  int maxh=max(H[a],m>=0?H[m]:0),i=m; 
  // Skip empty plateaus, and also handle the current (possibly incomplete) one
  // via maxh, which is the cap already reached by the predecessor.
  while(i>0&&T[i]==T[i-1])--i;
  int u=t;
  // Until j observations are inserted, their optimal charge is zero.
  for(;u>max(16,t-j);--u){
   while(i>0&&T[i]+1==u){
    maxh=max(maxh,H[i-1]);
    --i;while(i>0&&T[i]==T[i-1])--i;
   }
  }
  if(maxh==H[0] || u==16)return H[0];
  for(auto &a:lev){fill(a.a.begin(),a.a.end(),0);fill(a.b.begin(),a.b.end(),0);}
  auto &base=lev[0];
  for(int r=t;r>u;){--r;int bit=(tape[r>>6]>>(r&63))&1;(bit?base.a:base.b)[r&(R-1)]++;}
  for(int k=0;k+1<(int)lev.size();k++){
   auto &a=lev[k],&z=lev[k+1];for(int i=0;i<a.half;i++){
    int p=i+a.half,c=a.a[i]+a.a[p],d=a.b[i]+a.b[p];
    if(a.split)z.a[i]=min(c,d),z.b[i]=min(a.a[i]+a.b[p],a.b[i]+a.a[p]);
    else z.a[i]=c,z.b[i]=d;
   }
  }
  auto &last=lev.back();
  for(int r=u;r>=16;r--){
   int cost=free1?min(last.a[0],last.b[0]):last.a[0];
   if(cost>=H[0]-maxh)return maxh;
   while(i>0&&T[i]+1==r){
    int val=H[i-1]-cost;
    maxh=max(maxh,val);
    --i;while(i>0&&T[i]==T[i-1])--i;
   }
   if(r==16)return max(maxh,H[0]-cost);
   const int lane=(r-1)&(R-1);int bit=(tape[(r-1)>>6]>>((r-1)&63))&1;
   (bit?base.a:base.b)[lane]++;
   for(int k=0;k+1<(int)lev.size();k++){
    auto &a=lev[k],&z=lev[k+1];int l=lane&(a.half-1),p=l+a.half;
    int c=a.a[l]+a.a[p],d=a.b[l]+a.b[p],x=c,y=d;
    if(a.split)x=min(c,d),y=min(a.a[l]+a.b[p],a.b[l]+a.a[p]);
    if(x==z.a[l]&&y==z.b[l])break;
    z.a[l]=x;z.b[l]=y;
   }
  }
  return maxh;
 }

};
int main(int argc,char**argv){
 auto tape=source();
 int layers=argc>4?atoi(argv[4]):32;
 vector<int> q(layers,8192/layers);q.back()+=8191-accumulate(q.begin(),q.end(),0);
 vector<int> H={8192}, prev(q.size()+1,16),next=prev,grand=prev,great=prev;
 for(int x:q)H.push_back(H.back()-x);
 assert(H.back()==1);
 int start=argc>1?atoi(argv[1]):2760;
 int limit=argc>2?atoi(argv[2]):4500, L=q.size();
 int mode=argc>3?atoi(argv[3]):3;
 string ck=argc>5?argv[5]:"";
 int from=0; if(!ck.empty()){ifstream f(ck);if(f>>from){for(auto* v:{&prev,&grand,&great})for(int& x:*v)f>>x;assert(f);for(int j=0;j<from;j++)nextlane(tape,N);}}
 for(int j=from;j<limit;j++){
  Work w(j);
  if(j<start||j==0){
   for(int l=1;l<=L;l++)next[l]=w.finish(tape,j,max(next[l-1],prev[l]),q[l-1],N);
  } else {

   Suffix engine(j);
   if(j>=2&&mode!=2)engine.make(prev,grand,great,H);
   auto ix=[&](int t){
    int h= j>=2&&mode!=2?engine.bound3(tape,j,prev,grand,great,H,t):engine.bound(tape,j,prev,grand,H,t);
    if(j>=2&&mode==4)h=min(h,engine.bound(tape,j,prev,grand,H,t));return int(upper_bound(H.begin(),H.end(),h,greater<int>())-H.begin())-1;};
   int step=max(64,2*(prev[L]-grand[L])+64), high=min(N,prev[L]+step);
   while(ix(high)<L&&high<N){step*=2;high=min(N,prev[L]+step);}
   if(high==N&&ix(high)<L){cout<<"fail "<<j+1<<endl;break;}
   auto bisect=[&](auto&& self,int a,int b,int u,int v)->void{
    if(u==v)return;
    if(b==a+1){for(int l=u+1;l<=v;l++)next[l]=b;return;}
    int c=(a+b)/2,w=ix(c);assert(u<=w&&w<=v);
    self(self,a,c,u,w);self(self,c,b,w,v);
   };
   int low=16;
   assert(ix(low)==0);
   bisect(bisect,low,high,0,L);
  }
  if(next[L]>N){cout<<"old fail "<<j+1<<endl;break;}
  if(j%256==255||j+1==start||j>=start&&j%32==31||j+1==limit)cout<<j+1<<" "<<next[L]<<endl;
  swap(great,grand);swap(grand,prev);swap(prev,next);
  nextlane(tape,N);
  if(!ck.empty()&&(j%32==31||j+1==limit)){ofstream f(ck);f<<j+1<<' ';for(auto* v:{&prev,&grand,&great})for(int x:*v)f<<x<<' ';f<<'\n';}
 }
}


