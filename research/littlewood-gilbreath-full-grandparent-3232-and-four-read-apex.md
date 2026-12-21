# Using the grandparent from the start certifies 3,714 terminal gaps and the two-read width

On the actual odd-prime prefix through 80,420,113, every list of **3,232 arbitrary positive terminal half-gaps ≤8,192** preserves the original prime-2 wall, with no appended parity reads. At width 3,232 the last appended column is permanently binary from depth **3,695,128**, before the old apex 4,692,519. The [warm-up grandparent replay](./littlewood-gilbreath-3029-grandparent-suffix-replay.md) reached 3,029; this run applies the [last-reflection rule](https://github.com/eliottcassidy2000/math/blob/1f68f114f8b633b254f3097803d1ea9102a4b285/research/littlewood-gilbreath-last-reflection-grandparent-suffix.md) starting immediately after the first appended column. The first column uses standard restarts with the old terminal parity tape.

Use 32 quotas: 31 of 256 and a final 255. The starting cap is 8,192. The three consecutive caps used per target deadline are the predecessor's at the last tick, the grandparent's cap resets at earlier plateau ends, and the start cap, each with its appropriate suffix. Both previous columns' cap-release vectors are retained. The reverse Pascal scan and early stopping are the same as the warm-up proof. The completed replay passes at width 3,714 by the old apex and first misses at 3,715 under this particular cap grid. It is not a claim of maximal width over ledgers, actual consecutive-prime appends, or infinite Gilbreath.

| Column | Permanent binary depth |
|---:|---:|
| 2,048 | 1,746,496 |
| 2,848 | 2,991,619 |
| 3,008 | 3,277,635 |
| 3,040 | 3,335,035 |
| 3,136 | 3,510,864 |
| 3,200 | 3,632,878 |
| 3,232 | 3,695,128 |
| 3,552 | 4,342,508 |
| 3,680 | 4,615,431 |
| 3,712 | 4,686,174 |
| 3,714 | ≤4,692,519 (deadline passed) |

## The separate normalized apex at 3,034 really uses four reads

In particular width **3,034** is now inside the certified range. Lucas' rule selects exactly appended gap offsets **1,498, 2,010, 2,522 and 3,034** in its normalized apex. An independent odd-only sieve and Lucas mask evaluation give old-prefix contribution **zero** at this width. Hence the normalized apex is simply the XOR of those four gap parities. All four independent parities are necessary if the only optional reads are literal half-gap parity reads. The original prime-2 wall still needs no reads. The completed run also verifies width **3,546**. At that width the normalized apex is **1 XOR the parities of gaps 1,498 and 3,546**. At width 3,674 the old contribution is 1 and there are four appended parity reads; width 3,706 has old contribution 0 and eight reads; width 3,714 has old contribution 1 and sixteen reads. Those four widths form the high-width end of the exact raw parity-read frontier inside this certified range. Their support sizes follow from the Lucas submask rule; the constants come from the same separate odd-prime sieve calculation. The original wall at all of these widths still needs zero appended parity reads.

## Replay

Compile as C++17 and run with arguments `0 4500`. The subsidiary `run` function is a standard packed reference; the entry point uses the full grandparent rule.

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
 vector<int> q(32,256); q.back()--;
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
  if(j%256==255||j+1==start||j>=start&&j%32==31||j+1==limit)cout<<j+1<<" "<<next[L]<<endl;
  swap(grand,prev);swap(prev,next);
  nextlane(tape,N);
 }
}

```