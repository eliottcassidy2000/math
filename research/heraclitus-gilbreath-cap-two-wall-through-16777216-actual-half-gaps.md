# Cap-two wall certificate through 16,777,216 genuine half-gaps

Extending the [two-million-prefix cap-two certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/4096338b19989e8982a2fb74fdc3aaf75c28f53e/abstract-concepts/gilbreath-cap-three-odd-ancestry-and-period-four-wall-language.md) eightfold, take the first 2²⁴ half-gaps between consecutive odd primes starting at 3. The final prime is **310,248,343**. The first row capped by two is at **depth 234**, and it begins with **1**. The preceding wall never exceeds one. This gives a verified finite handoff, not a proof for larger prime prefixes.

| Half-gap count | Final prime | First cap 5 | First cap 4 | First cap 3 | First cap 2 | First nonzero position in cap-two row (0-based) |
|---:|---:|---:|---:|---:|---:|---:|
| 1,048,576 | 16,290,089 | 133 | 138 | 140 | 144 | 1 |
| 2,097,152 | 34,136,077 | 155 | 158 | 160 | 160 | 5 |
| 4,194,304 | 71,378,621 | 155 | 158 | 160 | 160 | 5 |
| 8,388,608 | 148,948,157 | 168 | 168 | 170 | 171 | 0 |
| 16,777,216 | 310,248,343 | 226 | 228 | 229 | 234 | 0 |

All five first nonzero entries in the cap-two rows are 1. By the [cap-two first-nonzero rule](https://github.com/eliottcassidy2000/abstract-structures/blob/85af5143eeb0ac969faeb7dcbcdf0d569fa83c76/abstract-concepts/gilbreath-ternary-first-nonzero-wall-certificate.md) the rest of each finite wall is safe. For the largest prefix the cap-three handoff agenda between depths 229 and 233 consists of just the heads at **232 and 233**, each of length one and equal to 1. Thus after depth 229 the [odd-head certificate](https://github.com/eliottcassidy2000/math/blob/1d00227d09f888f2cb3998b172ca8080ba114533/research/gilbreath-cap-three-odd-head-first-crossing.md) needs only two height reads at parity-determined addresses, before the cap-two certificate takes over. The replay directly checks those same shallow wall entries too.

The 2²¹ and 2²² prefixes have exactly the same four cap thresholds, whereas the last doubling raises the two-cap depth by 63. These data do not support treating depth as a fixed or smoothly increasing function of prefix length. [High prime runs at fixed depth](https://github.com/eliottcassidy2000/math/blob/cffc67ce7872842f8515053725e7d6778de8c6f7/research/littlewood-gilbreath-geometric-runs-linear-ratio.md) independently obstruct replacing this moving depth by a constant.

## Replay

Compile with a C++17 compiler and optimization. The odd sieve marks from p² (only odd numbers are stored) and successively outputs actual adjacent primes, so there is no probable-prime assumption. The largest row fits in 16-bit heights once the raw gaps do, since taking absolute differences of nonnegative entries cannot increase the cap. Every smaller prefix is the corresponding initial part of each folded row; the grouped maximum pass does not alter the folds. The argument checks the wall exactly until the finite cap-two certificate applies.

```cpp
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>
using namespace std;
struct Rec{int a=-1,b=-1,c=-1,f=-1,heads=0,reads=0,j=-1,lead=-1;};
int main(){
 const int K=24,N=1<<K,LIM=350000000;
 vector<uint8_t> composite(LIM/2+1);
 for(int p=3;p<=LIM/p;p+=2)if(!composite[p>>1])for(int j=(p*p)>>1;j<int(composite.size());j+=p)composite[j]=1;
 vector<uint16_t>a(N),b(N);
 int prev=3,n=0;for(int p=5;p<=LIM&&n<N;p+=2)if(!composite[p>>1]){if((p-prev)/2>65535)return 7;a[n++]=(p-prev)/2;prev=p;if(n>=1<<20&&(n&(n-1))==0)cout<<"endpoint "<<n<<" "<<prev<<endl;}if(n!=N)return 1;
 vector<uint8_t>().swap(composite);
 Rec R[25];int outstanding=K-19;
 for(int t=0;t<N&&outstanding;t++){
 if(a[0]>1){cerr<<"unsafe "<<t<<endl;return 2;}
 int off=0;uint16_t maxa=0;
 for(int k=20;k<=K;k++){
  int end=(1<<k)-t;if(end<=0)return 3;if(R[k].f>=0)continue;
  auto &x=R[k];
  auto m=*max_element(a.begin()+off,a.begin()+end);maxa=max(maxa,m);off=end;
  if(maxa<=5&&x.a<0)x.a=t;
  if(maxa<=4&&x.b<0)x.b=t;
  if(maxa<=3&&x.c<0)x.c=t;
  if(maxa<=2){x.f=t;x.j=0;while(x.j<end&&!a[x.j])x.j++;x.lead=(x.j<end?a[x.j]:0);if(x.lead>1)return 4;outstanding--;cout<<"result "<<k<<" "<<x.a<<" "<<x.b<<" "<<x.c<<" "<<x.f<<" "<<x.heads<<" "<<x.reads<<" "<<x.j<<" "<<x.lead<<endl;}
  else if(x.c>=0&&(a[0]&1)){x.heads++;int j=0;for(;j<end&&(a[j]&1);j++){x.reads++;if(a[j]==3)return 5;}if(k==K)cout<<"head "<<t<<" length "<<j<<endl;}
 }
 if(!outstanding)break;
 for(int i=0;i<N-t-1;i++){int z=int(a[i+1])-a[i];b[i]=(z<0?-z:z);}a.swap(b);
 }
 return outstanding?6:0;
}
```
