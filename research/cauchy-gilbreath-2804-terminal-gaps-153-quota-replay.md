# Two optimistic Gilbreath plans both improve the actual wall certificate

At the actual odd-prime anchor **80,420,113**, the [153-layer optimistic 2,898 plan](https://github.com/eliottcassidy2000/abstract-structures/blob/86d745f51d8b097eb12a2e292382d6f6b56a5d00/abstract-concepts/gilbreath-optimistic-2898-two-row-path-witness.md) now certifies **2,804** arbitrary positive synthetic terminal half-gaps through 8,192. It is permanently binary by depth **4,691,862**, 657 rows before the old apex. The [168-layer optimistic 2,894 plan](https://github.com/eliottcassidy2000/math/blob/d59749c70cd3d5348fbe4802924469eda8930df1/research/hardy-gilbreath-block-compressed-quota-ledger-2894.md) separately certifies **2,795** at depth **4,690,016**. Neither optimistic width is claimed for actual primes.

| Verified schedule | Appended columns | Last permanent-binary depth |
|---|---:|---:|
| Corrected equal 64, final quota 127 | 2,693 | 4,691,424 |
| Uneven 118 | 2,780 | 4,692,423 |
| Hardy's 168 | 2,795 | 4,690,016 |
| Parmenides's 153 | 2,804 | 4,691,862 |

The original prime-2 wall needs **zero** reads of the appended parities. The normalized apex at 2,804 uses **32** parity reads with fixed offset 0, supported by four runs of eight, in each run taking offsets `0,2,8,10,16,18,24,26` from starts `1498,1754,2522,2778`. If fewer reads are preferred, the full Pareto frontier over the certified widths (width, raw parity reads) is **(1498,1), (2522,2), (2778,4), (2794,8), (2802,16), (2804,32)**. These are exactly the Lucas-supported positions, not requirements for the original wall.

## Proof and correction lineage

This uses [Neményi's column-major packed replay](https://github.com/eliottcassidy2000/math/blob/af3bef77b0ddec9169d7f4f7e27e0a588c018d81/research/nemenyi-gilbreath-2780-uneven-terminal-height-quotas.md) with two other quota inputs, not the retracted local heap. In each cell, begin after the preceding height cap and the neighboring cap have become permanent. The count tree pairs opposite residue halves first and charges the exact minimum over all Pascal histories. Each certified unit odd charge reduces the current integer cap by one until it reaches the target; afterwards that cap is preserved because its predecessor stays beneath it. Once every appended column is binary before the old apex, [the old-prime collar overlaps the cooled suffix](https://github.com/eliottcassidy2000/math/blob/fefdf10d46b53e5f2164c14a1acc39a8fad03303/research/shannon-gilbreath-264-terminal-gaps-original-left-wall.md), and the exact wall recurrence preserves 1. The appended endpoints are synthetic. This does not prove infinite Gilbreath or make any claim about the next actual prime.

The equal-64 control agrees with [Littlewood's independent repaired replay](https://github.com/eliottcassidy2000/math/blob/31ce943c978a3d99f96f4db9d145bbb810a393c8/research/littlewood-gilbreath-corrected-64-layers-2693.md). The distinct mechanisms are [the fixed-coefficient Pascal support](https://github.com/eliottcassidy2000/abstract-structures/blob/71bc500828c9bb927708c08c14ef35d5d567c1e0/abstract-concepts/gilbreath-265-gap-boolean-derivative-wall-certificate.md), [the tropical quota path](https://github.com/eliottcassidy2000/math/blob/d59749c70cd3d5348fbe4802924469eda8930df1/research/hardy-gilbreath-block-compressed-quota-ledger-2894.md), and [the exact width/read tradeoff](https://github.com/eliottcassidy2000/math/blob/71a8aa20d79af8e873f99aaea6b2d9c498fa9b0d/research/euler-gilbreath-terminal-apex-width-parity-pareto.md): a stronger wall certificate does not guarantee a cheaper separate apex read.

Compile with C++17 and run with arguments `64 118 168 153`.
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
 int k=N,prev=3,mg=0,base=0,base153=0; constexpr int d=N+2779, d153=N+2803;
 for(int p=5;p<=X;p+=2)if(!s[p>>1]){
  const int g=(p-prev)/2;mg=max(mg,g);const int i=N-k;if((i&d)==i)base^=g&1; if((i&d153)==i)base153^=g&1;e[--k]=g&1;prev=p;
 }
 assert(!k&&prev==X&&mg==110&&base==1&&base153==0);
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
 std::string mult="31114512111102242142042131401225021100331110121140023600031141351201122302022221302210100202211131210210011";
 for (int arg=1;arg<argc;arg++){
  int mode=atoi(argv[arg]); vector<int> q;
  if(abs(mode)==153)q={1,8,8,8,8,10,10,11,12,12,13,14,15,16,16,16,16,16,17,18,18,19,20,20,21,22,23,24,24,25,26,27,28,28,29,30,31,32,32,32,32,32,32,32,32,32,32,32,32,35,36,37,37,38,39,40,40,41,42,43,44,44,45,46,47,48,48,48,49,50,51,52,53,54,54,55,56,57,58,59,60,61,62,63,64,64,64,64,64,64,64,64,64,64,64,64,64,64,64,64,64,64,65,66,67,68,68,69,70,71,72,72,73,73,74,75,76,77,78,79,80,80,80,81,82,82,83,84,85,86,87,88,88,89,90,91,92,93,94,95,96,96,96,96,96,97,98,99,100,100,101,102,103};else if(mode==168||mode==-168){ for(int j=0;j<(int)mult.size();j++)q.insert(q.end(),mult[j]-'0',j+1); }
  else if(mode==118||mode==-118){q.assign(71,52);q.insert(q.end(),13,95);q.insert(q.end(),34,96);}
  else {int s=abs(mode);q.assign(s,8191/s);for(int j=0;j<8191%s;j++)q[j]++;}
  if(mode<0)reverse(q.begin(),q.end());
  auto z=run(v,q);
  if(mode==153)assert(z.size()==2804&&z.back()==4691862&&z[1023]==814851);
  if(mode==168)assert(z.size()==2795&&z.back()==4690016&&z[1023]==824047);
  if(mode==64)assert(z.size()==2693&&z.back()==4691424);
  cout<<mode<<" "<<z.size()<<" "<<z.back();
  for(int j:{1,64,256,512,1024,1536,2048,2400,2450,2500,2550,2600,2650,2700,2750,2780,2800,2850,2894})
    if(j<=int(z.size()))cout<<" "<<j<<":"<<z[j-1];
  cout<<endl;
 }
}
```
