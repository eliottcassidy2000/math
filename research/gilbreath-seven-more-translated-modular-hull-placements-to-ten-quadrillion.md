# Seven further translated modular-alias placements excluded through 10^16

The [same-line hull classification](https://github.com/eliottcassidy2000/math/blob/4389800eed7d85e0e98c65122b44a5f0b56ecfa6/research/gilbreath-modular-alias-sharp-two-window-hulls.md) supplies the two loop families. The [wanted/interior Pareto calculation](https://github.com/eliottcassidy2000/math/blob/f760e755e3bde3857834a0abf09d0d0eb2ae9482/research/gilbreath-modular-alias-hulls-required-and-interior-pareto.md) and [exact singular-series comparison](https://github.com/eliottcassidy2000/math/blob/02b4483aaf885dec35838797b16e4d4b146d2e18/research/gilbreath-modular-alias-hulls-exact-singular-series-and-extra-site-ranking.md) prioritize 756 and 776. Independent [earlier checks](https://github.com/eliottcassidy2000/math/blob/e72219661c17f9a35b8b79341df77ebb15b507fe/research/gilbreath-all-nine-pareto-hulls-excluded-to-10e15.md) exclude all nine frontier placements below start 10^15. Here the whole hull is bounded by 10^16 for six frontier placements and a seventh placement at the same hull 776 that is not on the frontier.

| Width | Hull | Loop parameter, tail, first window, shift | Starts after 31# | After 499 | After 739 | After 997 |
|---:|---:|---|---:|---:|---:|---:|
|13|756|61, 3, B, 510|438770369|43|8|1|
|13|776|61, 13, B, 510|518546795|54|11|3|
|13|776|61, 28, A, 480|239329320|35|6|1|
|15|1242|182, 3, B, 690|103659494|2|0|0|
|15|1254|182, 9, B, 690|107498735|0|0|0|
|15|1286|47, 10, A, 990|38292691|0|0|0|
|15|1290|47, 12, A, 990|43079277|2|0|0|

The five surviving starts after 997 all fail at a wanted site, before any tests on unwanted interior sites. Explicit nontrivial factors for the rejections:

| Start | Offset | Required composite | Divisor |
|---:|---:|---:|---:|
|1574122214217647|2|1574122214217649|14058899|
|6010117083143267|6|6010117083143273|38402549|
|6763306771003877|0|6763306771003877|37567|
|5798714563404857|2|5798714563404859|357293|
|7099532115051287|0|7099532115051287|304903|

This is not an exclusion for neighboring hulls or any larger search interval. Start phases come from sieving the translated union, as suggested by the [common-wheel switch cubes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-wheel-switch-cubes-and-three-way-sieve-coupling.md). The seventh placement keeps the physical translation rather than identifying equal-length hulls, using the [cross-hole atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/ccad4c7691b9d5ae5e2f0066b511bdbeb04ca96d/abstract-concepts/cross-hole-guard-matching-and-signed-separation.md). [Addressed fold audits](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fold-right-edge-preimages-and-addressed-bit-audits.md) keep the sensor coordinate distinct from each physical prime offset.

## Exact replay

Build with `g++ -O3 -std=c++17 scan.cpp -o scan` and run `./scan 10000000000000000`. Starts at most 997 are checked by exact trial division. The later checks use strong base 2 only for rejection; the five rejections also have the explicit factors above. All wanted offsets for each placement are listed via the generating arrays.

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
struct Test{int p;array<unsigned char,1000> hit{};};
void run(const char *name,const vector<int>& T,int wheel,U cap){
 vector<U> phases={0};U M=1;vector<Test> bank;
 for(int p=2;p<=997;++p)if(trial(p)){
  Test f;f.p=p;for(int d:T)f.hit[(p-d%p)%p]=1;
  if(p<=wheel){vector<U> next;for(U r:phases)for(U n=r;n<r+M*p;n+=M)if(!f.hit[n%p])next.push_back(n);
   phases.swap(next);M*=p;
  }else bank.push_back(f);
 }
 U starts=0, survivors=0,passing=0; vector<U> stages(4); vector<U> first;
 for(U n=2;n<=997;n++)if(all_of(T.begin(),T.end(),[&](int d){return trial(n+d);}))cout<<name<<" small all-prime "<<n<<endl;
 vector<U> untested(T.size());
 for(U r:phases)for(U n=r;n+T.back()<=cap;n+=M){
  ++starts;if(n<=499)continue;
  const int p0=wheel==29?31:37;
  if(bank[0].hit[p0==31?n%31:n%37])continue;
  bool ok=true;int stop=998;for(size_t i=1;i<bank.size();++i)if(bank[i].hit[n%bank[i].p]){ok=false;stop=bank[i].p;break;} for(int j=0;j<4;++j)if(stop>array<int,4>{199,499,739,997}[j])++stages[j];
  if(!ok)continue;
  ++survivors;cout<<name<<" trial-survivor "<<n<<endl;size_t i=0;for(;i<T.size();++i){++untested[i];if(!strong2(n+T[i]))break;}
  if(i==T.size()){++passing;cout<<name<<" strong2 "<<n<<endl;}else cout<<name<<" composite "<< n+T[i]<<" at offset "<<T[i]<<endl;
 }
 cout<<name<<" cap "<<cap<<" phases "<<phases.size()<<" M "<<M<<" starts "<<starts<<" sieve "<<survivors<<" strong2 "<<passing<<" prefix "<<endl;
 for(U t:stages)cout<<t<<" ";cout<<endl;
 for(U t:untested)cout<<t<<" ";cout<<endl;
}
int main(int argc,char **argv){U cap=argc>=2?stoull(argv[1]):10000000000000000ULL;
run("width13-hull756-61-3-B",joined(offsets({1,2,4,8,61,2,4,8,16,2,4,8,3}),offsets({1,2,4,8,16,2,4,8,61,2,4,8,3}),510),31,cap);
run("width13-hull776-61-13-B",joined(offsets({1,2,4,8,61,2,4,8,16,2,4,8,13}),offsets({1,2,4,8,16,2,4,8,61,2,4,8,13}),510),31,cap);
run("width13-hull776-61-28-A",joined(offsets({1,2,4,8,16,2,4,8,61,2,4,8,28}),offsets({1,2,4,8,61,2,4,8,16,2,4,8,28}),480),31,cap);
run("width15-hull1286-47-10-A",joined(offsets({1,2,4,8,16,47,4,8,16,2,4,8,16,2,10}),offsets({1,2,4,8,16,2,4,8,16,47,4,8,16,2,10}),990),31,cap);
run("width15-hull1290-47-12-A",joined(offsets({1,2,4,8,16,47,4,8,16,2,4,8,16,2,12}),offsets({1,2,4,8,16,2,4,8,16,47,4,8,16,2,12}),990),31,cap);
run("width15-hull1242-182-3-B",joined(offsets({1,2,4,8,16,2,4,8,16,182,4,8,16,2,3}),offsets({1,2,4,8,16,182,4,8,16,2,4,8,16,2,3}),690),31,cap);
run("width15-hull1254-182-9-B",joined(offsets({1,2,4,8,16,2,4,8,16,182,4,8,16,2,9}),offsets({1,2,4,8,16,182,4,8,16,2,4,8,16,2,9}),690),31,cap);
}
```
