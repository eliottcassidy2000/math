# Uneven height quotas certify 2,780 arbitrary cap-8,192 Gilbreath appends

On the fixed, actual odd-prime half-gap ancestry ending at **80,420,113**, **2,780 arbitrary positive synthetic half-gaps ≤8,192** can be appended. All appended columns are permanently binary by old depth **4,692,423**, 96 before the old apex at 4,692,519. The original prime-2 left wall stays 1 without any appended parity reads, by the same [left-wall transfer](./shannon-gilbreath-264-terminal-gaps-original-left-wall.md). This is a finite fixed-ancestry theorem, not a claim about arbitrary consecutive-prime prefixes.

The tested 118-layer schedule is [Littlewood's uneven optimistic candidate](./littlewood-gilbreath-pascal-quota-sorting-and-actual-counterexample.md): use 71 quotas of 52, then 13 of 95, and finally 34 of 96. Its optimistic ceiling was 2,866. The actual source, not an optimistic window, supplies every computed charge. Quotas sum to 8,191. At each cell start after both its own previous height and its left predecessor at the new height are certified, then use the exact minimum odd count over all possible appended parity histories. The 2,781st column exceeds the old deadline under this schedule and ledger; it is not a counterexample.

| Column | Permanent binary depth |
|---:|---:|
| 1 | 16,498 |
| 256 | 126,047 |
| 1024 | 840,829 |
| 2048 | 2,711,827 |
| 2500 | 3,873,746 |
| 2700 | 4,450,785 |
| 2780 | 4,692,423 |

At the new normalized apex the readout is **1 XOR the parities of appended gaps 1498, 1500, 1754, 1756, 2522, 2524, 2778 and 2780**. Lucas' rule selects just those eight append positions. The fixed 1 is evaluated from the original half-gap tape. This is distinct from the original prime-2 wall, which needs zero reads.

## The actual order sensitivity

Reversing the identical multiset (34 of 96, then 13 of 95, then 71 of 52) certifies **2,713**, not 2,780. Its last finished depth is 4,689,991. The two schedules have the same 16,498 first-column depth, but by column 1,024 the reverse order is already 73,982 ticks later. This is a fixed prime-derived example where reordering quotas changes the proof, as opposed to the small synthetic example where the preferred ordering reverses. Invoke the replay with `-118` for the reverse plan. Other near-uniform ascending/descending widths tested on the same tape: 48 layers 2,611/2,608; 64 layers 2,693/2,693; 72 layers 2,717/2,716; 80 layers 2,734/2,732; 112 layers 2,773/2,771.

## Column-major packed replay

Compile with a standard C++17 compiler and run with arguments `-32 118`. The first case reproduces the complete frontier of [the 32-layer baseline](./littlewood-gilbreath-2450-terminal-gaps-32-layers.md). The replay uses the same deterministic Pascal charge oracle but visits all height layers at one column before advancing to the next column. This permits reuse of one parity tape, packed as uint64 words. Going one column right is the *exclusive prefix XOR* in time. Six shift-and-XOR steps per word, plus the previous word's last prefix bit, give the entire next tape. Since this merely changes the order of independent cells of the same north-west dependency ledger, the deadlines do not change.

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
int main(int argc,char**argv){
 auto v=source();
 for(int a=1;a<argc;++a){
  int s=atoi(argv[a]);bool descending=s<0;s=abs(s);vector<int> q(s,8191/s);
  for(int j=s-(8191%s);j<s;j++)q[j]++;
  if(s==118){q.assign(71,52);q.insert(q.end(),13,95);q.insert(q.end(),34,96);}
  if(descending)reverse(q.begin(),q.end());
  auto z=run(v,q);
  if(s==118&&descending)assert(z.size()==2713&&z.back()==4689991);
  if(s==118&&!descending){
   assert(z.size()==2780&&z.back()==4692423&&z[1023]==840829);
   vector<int> active;const int d=N+2779;
   for(int i=1;i<=2780;i++)if(((N+i-1)&d)==N+i-1)active.push_back(i);
   assert((active==vector<int>{1498,1500,1754,1756,2522,2524,2778,2780}));
  }
  if(s==32&&descending)assert(z.size()==2450&&z.back()==4691686&&z[1023]==1242425);
  cout<< (descending?-s:s)<<" "<<z.size()<<" "<<z.back();
  for(int j:{1,64,256,512,1024,1536,2048,2400,2450,2500,2550,2600,2650,2700})
   if(j<=int(z.size()))cout<<" "<<j<<":"<<z[j-1];
  cout<<endl;
 }
}
```
