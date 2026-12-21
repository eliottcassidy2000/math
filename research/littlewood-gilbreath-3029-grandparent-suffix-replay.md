# Grandparent suffix replay certifies 3,029 terminal Gilbreath half-gaps

Fix the actual odd-prime half-gap ancestry through **80,420,113**. Every list of **3,029 arbitrary positive terminal half-gaps at most 8,192** keeps the original prime-2 wall all one, without any appended parity reads. This is a finite fixed-ancestry certificate. It does not establish a uniform gap cap, certify that synthetic values are consecutive-prime gaps, or prove infinite Gilbreath.

Use the [153-layer restart plan](./gauss-gilbreath-2804-actual-terminal-quota-replay.md) unchanged through appended column 2,560. For each later column use the [last-reflection grandparent bound](./littlewood-gilbreath-last-reflection-grandparent-suffix.md) on the same height grid: keep the cap of the previous column at the last tick, but for each earlier possible last reflection use the cap of the column two positions left, and charge exact minimum odd parity over the remaining suffix. Two-column predecessor state is retained throughout the sweep. Every reported permanent binary time is before the old apex 4,692,519. The [wall transfer](./shannon-gilbreath-264-terminal-gaps-original-left-wall.md) therefore applies.

| Appended column | Binary by old depth |
|---:|---:|
| 2,048 | 2,658,822 |
| 2,560 | 3,973,666 |
| 2,800 | 4,327,176 |
| 2,925 | 4,521,407 |
| 3,000 | 4,644,707 |
| 3,020 | 4,677,451 |
| 3,025 | 4,684,054 |

Column 3,029 passes by the old deadline; the replay's first failed deadline is **3,030**. That failure only concerns this selected schedule and ledger. The separate normalized-apex parity selection is not the original wall readout. In particular the conjectured usefulness of reaching 3,034 (four normalized parity reads) is not asserted here. The [optimistic grandparent width 4,322](./littlewood-gilbreath-optimistic-grandparent-ceiling-4322.md) is not an actual-source attainment.

## How the reverse deadline scan is checked

For a deadline t, start with the maximum of the predecessor cap at t−1 and the grandparent cap at t−2. Each older grandparent plateau that retired at time u contributes its previous height minus the minimum charge on [u+1,t). The first term uses initial height B and [16,t). Feed parity ticks into the same opposite-half Pascal tree in decreasing time, and stop when its minimum charge already pays B minus the largest cap term seen. The first j inserted ticks have guaranteed minimum zero, since the j unknown initial parity coordinates span all length-j reports. They can be inserted together. The complete cap bound is nonincreasing in time: every existing suffix term can only fall, and the newest one is bounded by the last grandparent cap already included. This justifies a binary search for all releases, splitting the range of pending heights at each measured deadline rather than re-running a binary search from scratch for every height.

For comparison, direct enumeration of the entire free parity vector agreed with the reverse deadline formula on **103,074** small random cap/word/deadline fixtures (up to seven free bits). The prime-derived run used the exact integer tree, not a probabilistic estimate.

## Replay

Compile as C++17 with optimization and run with arguments `2560 4095`. The first `run` function is a reference from the standard packed sweep; the entry point uses the hybrid ledger described above.

```cpp
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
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
 const vector<int> q={1,8,8,8,8,10,10,11,12,12,13,14,15,16,16,16,16,16,17,18,18,19,20,20,21,22,23,24,24,25,26,27,28,28,29,30,31,32,32,32,32,32,32,32,32,32,32,32,32,35,36,37,37,38,39,40,40,41,42,43,44,44,45,46,47,48,48,48,49,50,51,52,53,54,54,55,56,57,58,59,60,61,62,63,64,64,64,64,64,64,64,64,64,64,64,64,64,64,64,64,64,64,65,66,67,68,68,69,70,71,72,72,73,73,74,75,76,77,78,79,80,80,80,81,82,82,83,84,85,86,87,88,88,89,90,91,92,93,94,95,96,96,96,96,96,97,98,99,100,100,101,102,103};
 vector<int> H={8192}, prev(q.size()+1,16),next=prev,grand=prev;
 for(int x:q)H.push_back(H.back()-x);
 assert(H.back()==1);
 int start=argc>1?atoi(argv[1]):2760;
 int limit=argc>2?atoi(argv[2]):3057, L=q.size();
 for(int j=0;j<limit;j++){
  Work w(j);
  if(j<start||j==0){
   for(int l=1;l<=L;l++)next[l]=w.finish(tape,j,max(next[l-1],prev[l]),q[l-1],N);
  } else {

   Suffix engine(j);
   auto ix=[&](int t){int h=engine.bound(tape,j,prev,grand,H,t);return int(upper_bound(H.begin(),H.end(),h,greater<int>())-H.begin())-1;};
   if(ix(N)<L){cout<<"fail "<<j+1<<endl;break;}
   auto bisect=[&](auto&& self,int a,int b,int u,int v)->void{
    if(u==v)return;
    if(b==a+1){for(int l=u+1;l<=v;l++)next[l]=b;return;}
    int c=(a+b)/2,w=ix(c);assert(u<=w&&w<=v);
    self(self,a,c,u,w);self(self,c,b,w,v);
   };
   int low=max(16,prev[1]);
   assert(ix(low)==0);
   bisect(bisect,low,N,0,L);
  }
  if(next[L]>N){cout<<"old fail "<<j+1<<endl;break;}
  if(j%256==255||j+1==start||j>=start&&j%5==4||j+1==limit)cout<<j+1<<" "<<next[L]<<endl;
  swap(grand,prev);swap(prev,next);
  nextlane(tape,N);
 }
}

```