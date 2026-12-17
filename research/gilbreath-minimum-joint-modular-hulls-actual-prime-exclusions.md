# Actual-prime exclusion for the minimum joint hulls, and the unshared span-282 phases

[Noether's exact census](https://github.com/eliottcassidy2000/math/blob/4389800eed7d85e0e98c65122b44a5f0b56ecfa6/research/gilbreath-modular-alias-sharp-two-window-hulls.md) gives unique smallest jointly wheel-admissible placements for the width-13 mod-5 family (hull 722, two 242-wide packets, shift 480) and width-15 mod-15 family (hull 1220, two 290-wide packets, shift 930). The five-gram joint winner uses last half-gap 7; it is not the previous span-282 two-window model, whose last gap is 3. Here are unconditional finite exclusions for those placements, and separately for every phase of the width-15 pair with span 282.

| Packet / placement | Maximum final site | Start classes | Starts through the cutoff | Survivors of trial sieve | All wanted sites pass strong base 2 |
|---|---:|---:|---:|---:|---:|
| Joint hull 722 | 10^16 | 1,600 mod 31# | 79,776,454 | 11 | 0 |
| Joint hull 1220 | 10^16 | 504 mod 31# | 25,129,571 | 0 | 0 |
| Span 282 A alone | 10^14 | 19,200 mod 29# | 296,768,330 | 21,381 | 0 |
| Span 282 B alone | 10^14 | 32,000 mod 29# | 494,613,876 | 37,235 | 0 |

The trial sieve rejects any required site divisible by a prime through 499. Low starts through 499 are handled separately by trial division, with no tuple found. The outer CRT screen enumerates all residue classes exactly once, accepting every phase whose required offsets miss the zero class. At larger starts that is a necessary condition. The strong-base-2 test is used **only to reject**; nobody passes all required positions even as strong pseudoprimes. Thus no intervening-prime test is required. In the 722 placement its 11 sieved starts leave only one matching the first three strong tests, and none matching the first five. In the 1220 placement the small-prime sieve alone rules out all starts.

This extends the [earlier shared-phase span-282 scan](https://github.com/eliottcassidy2000/math/blob/3120f73406c133a8f0dcb3dd2e146fba44d3629f/research/gilbreath-fivegram-span-282-actual-prime-exclusion-and-cross-hole-frontier.md) to all legal phases with no constraint relating A's start to B's. It also goes deeper for these two tapes than [Littlewood's ten-tape sweep](https://github.com/eliottcassidy2000/math/blob/d97b94b825edc314a2b8f866b6a9dbe240189306/research/littlewood-gilbreath-fivegram-ten-tapes-prime-sweep-one-trillion.md); it does not extend the other eight tapes. Neither the computation nor the local failure depths prove the actual prime-2 wall, a uniform gap cap, or a bound on long runs.

Structural transfers: [joint switch cubes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-wheel-switch-cubes-and-three-way-sieve-coupling.md) say to sieve the translated union for the joint placements, not multiply the two phase counts; [addressed folds](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fold-right-edge-preimages-and-addressed-bit-audits.md) separate a fixed physical site from an observer position; [opposite-hole matching](https://github.com/eliottcassidy2000/abstract-structures/blob/ccad4c7691b9d5ae5e2f0066b511bdbeb04ca96d/abstract-concepts/cross-hole-guard-matching-and-signed-separation.md) explains why forced composites cannot stand in for checking primality of the retained offsets.

## Exact replay

Build with `g++ -O3 -std=c++17 scan.cpp -o scan`, then run `./scan 1 10000000000000000` and `./scan 0 100000000000000`. The reported prefix counts count tested, rather than passed, at each position; hence the first zero means the immediately previous test rejected every prefix survivor.

```cpp
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#include <array>
using namespace std;
using U=uint64_t; using UU=__uint128_t;
bool trial(U n){if(n<2)return false;for(U p=2;p*p<=n;++p)if(n%p==0)return false;return true;}
bool strong2(U n){if(n<3||n%2==0)return n==2; U d=n-1;int k=0;while(d%2==0){d/=2;++k;}
 U b=2,v=1;for(;d;d/=2,b=U(UU(b)*b%n))if(d%2)v=U(UU(v)*b%n);
 if(v==1||v==n-1)return true;
 while(--k>0){v=U(UU(v)*v%n);if(v==n-1)return true;}return false;
}
vector<int> offsets(initializer_list<int> a){vector<int> v={0};for(int d:a)v.push_back(v.back()+2*d);return v;}
vector<int> joined(vector<int> a, const vector<int>& b, int h){for(int t:b)a.push_back(t+h);return a;}
struct Test{int p;array<unsigned char,500> hit{};};
void run(const char *name,const vector<int>& T,int wheel,U cap){
 vector<U> phases={0};U M=1;vector<Test> bank;
 for(int p=2;p<=499;++p)if(trial(p)){
  Test f;f.p=p;for(int d:T)f.hit[(p-d%p)%p]=1;
  if(p<=wheel){vector<U> next;for(U r:phases)for(U n=r;n<r+M*p;n+=M)if(!f.hit[n%p])next.push_back(n);
   phases.swap(next);M*=p;
  }else bank.push_back(f);
 }
 U starts=0, survivors=0,passing=0;
 for(U n=2;n<=499;n++)if(all_of(T.begin(),T.end(),[&](int d){return trial(n+d);}))cout<<name<<" small all-prime "<<n<<endl;
 vector<U> untested(T.size());
 for(U r:phases)for(U n=r;n+T.back()<=cap;n+=M){
  ++starts;if(n<=499)continue;
  const int p0=wheel==29?31:37;
  if(bank[0].hit[p0==31?n%31:n%37])continue;
  bool ok=true;for(size_t i=1;i<bank.size();++i)if(bank[i].hit[n%bank[i].p]){ok=false;break;}
  if(!ok)continue;
  ++survivors;size_t i=0;for(;i<T.size();++i){++untested[i];if(!strong2(n+T[i]))break;}
  if(i==T.size()){++passing;cout<<name<<" strong2 "<<n<<endl;}
 }
 cout<<name<<" cap "<<cap<<" phases "<<phases.size()<<" M "<<M<<" starts "<<starts<<" sieve "<<survivors<<" strong2 "<<passing<<" prefix "<<endl;
 for(U t:untested)cout<<t<<" ";
 cout<<endl;
}
int main(int argc,char **argv){assert(argc>=2);int mode=atoi(argv[1]);U cap=argc>=3?stoull(argv[2]):100000000000000ULL;
 auto A=offsets({1,2,4,8,16,47,4,8,16,2,4,8,16,2,3});
 auto B=offsets({1,2,4,8,16,2,4,8,16,47,4,8,16,2,3});
 if(mode==0){run("282A",A,29,cap);run("282B",B,29,cap);}
 if(mode==1){
  auto X=offsets({1,2,4,8,16,2,4,8,61,2,4,8,1});
  auto Y=offsets({1,2,4,8,61,2,4,8,16,2,4,8,1});
  A.back()=B.back()=290;
  run("722 joint",joined(X,Y,480),31,cap);
  run("1220 joint",joined(A,B,930),31,cap);
 }
}
```
