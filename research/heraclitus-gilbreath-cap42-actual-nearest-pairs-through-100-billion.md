# Nearest actual cap-42 Gilbreath pairs through 100 billion

The [20-billion four-shape census](https://github.com/eliottcassidy2000/math/blob/a5b619f5ca08ee9cac8de1edead7dec7da88bc7b/research/weil-gilbreath-actual-prime-sharp-tied-gap-cap-42.md) and the [one-billion unrestricted search for the two unreflected shapes](https://github.com/eliottcassidy2000/math/blob/900fbd015917c6e05ce03914d32a12adfeedf351/research/ramanujan-gilbreath-cap42-any-spacing-billion-start-census.md) motivate an exact nearest-pair census of all four oriented shapes. Both starts range through 10¹¹. Every reported interval consists of eight **consecutive primes**, not just eight prime marks.

Use A=(0,2,42,54,68,80,120,144), B=(0,2,44,50,72,78,120,144) and their reflections A*,B* in span 144. The apices are 1 for A or A*, and 7 for B or B*. The two shapes of each orientation have the same three free-offset moments, pins, and signed tape including ties.

| First shape | Second shape | Least spacing | Attaining starts |
|---|---|---:|---|
| A | B | 2,711,697,030 | 16,419,292,709 and 19,130,989,739 |
| B | A | **1,579,692,540** | **82,875,228,389 and 84,454,920,929** |
| A* | B* | 2,009,146,020 | 54,943,387 and 2,064,089,407 |
| B* | A* | 2,898,124,530 | 94,044,426,247 and 96,942,550,777 |

Only matched orientations have the same signed tape. The closest pair among them is the B-then-A pair. Its two verified prime lists are:

```
82875228389 82875228391 82875228433 82875228439 82875228461 82875228467 82875228509 82875228533
84454920929 84454920931 84454920971 84454920983 84454920997 84454921009 84454921049 84454921073
```

There are 620, 1,381, 586, 1,325 all-marked-prime placements for A,B,A*,B*, respectively, and 4, 8, 3, 11 consecutive placements. The census of marks below one billion reproduces 43,97 on A,B, and the marks through 20 billion reproduce 237,496,218,481. There is no interval overlap to consider for the displayed four minima: all successive eligible starts of the opposite shape are either far apart or not closer than the displayed minima, as can be checked directly from the lists printed by the replay. For the disjoint-pair search the comparison explicitly requires the two starts to differ by more than 144.

## Completeness

For each shape build the exact CRT wheel through 23, then test against every prime through 997. Those are sound exclusions for starts above 997. For starts 2 through 997, test the marked values by exact trial division without a wheel veto, so a marked value equal to a small prime is not thrown out. Strong-witness failures exclude composites among the remaining marks; every possible survivor is certified by trial division, including all potential odd interlopers in its interval. For a fixed second start b, the closest disjoint earlier placement is the greatest qualified first start a with a+144<b. Merging the sorted lists gives the exact four minima. These are finite minima, not lower bounds on spacings at arbitrarily large starts.

```cpp
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>
using namespace std;
using U=uint64_t; using Z=__uint128_t;
vector<int> ps(int n){vector<char>a(n+1,1);vector<int>P;for(int p=2;p<=n;p++)if(a[p]){P.push_back(p);if(p<=n/p)for(int i=p*p;i<=n;i+=p)a[i]=0;}return P;}
U powm(U a,U e,U n){U b=1;while(e){if(e&1)b=Z(b)*a%n;a=Z(a)*a%n;e>>=1;}return b;}
bool mr(U n){U d=n-1,s=0;while(!(d&1)){d>>=1;s++;}for(U a:{2ULL,3ULL,5ULL,7ULL,11ULL,13ULL,17ULL}){U x=powm(a,d,n);if(x==1||x==n-1)continue;bool ok=0;for(U j=1;j<s;j++){x=Z(x)*x%n;if(x==n-1){ok=1;break;}}if(!ok)return 0;}return 1;}

int main(){
 const U LIM=100000000000ULL;
 auto P=ps(316229);
 vector<vector<int>> T={{0,2,42,54,68,80,120,144},{0,2,44,50,72,78,120,144}};
 for(int i=0;i<2;i++){auto H=T[i];for(int &h:H)h=144-h;reverse(H.begin(),H.end());T.push_back(H);}
 auto trial=[&](U n){if(n<2)return false;for(int p:P){if(U(p)*p>n)return true;if(n%p==0)return n==U(p);}return true;};
 vector<vector<U>> A(4);
 for(int idx=0;idx<4;idx++){
  const auto &H=T[idx];vector<vector<char>> good;
  for(int p:P){if(p>997)break;good.emplace_back(p,1);for(int h:H)good.back()[(p-h%p)%p]=0;}
  U W=1;vector<U> R={0};int j=0;
  for(;P[j]<=23;j++){int p=P[j];vector<U>S;for(U u:R)for(int h=0;h<p;h++){U t=u+h*W;if(good[j][t%p])S.push_back(t);}W*=p;R=move(S);}
  U mark1=0,mark20=0,mark100=0;
  auto mark=[&](U n){mark100++;if(n<=20000000000ULL)mark20++;if(n<1000000000ULL)mark1++;
     for(int h=0;h<=144;h+=2)if(!binary_search(H.begin(),H.end(),h)&&trial(n+h))return;
     A[idx].push_back(n);};
  auto marks=[&](U n){for(int h:H)if(!trial(n+h))return false;return true;};
  for(int n=2;n<=997;n++)if(marks(n))mark(n);
  for(U z=0;z<=LIM;z+=W)for(U a:R){
   U n=z+a;if(n<=997||n>LIM)continue;int i=j;
   for(;i<int(good.size())&&good[i][n%P[i]];i++){}if(i<int(good.size()))continue;
   bool ok=1;for(int h:H)if(!mr(n+h)){ok=0;break;}if(ok&&marks(n))mark(n);
  }
  sort(A[idx].begin(),A[idx].end());
  cout<<idx<<" "<<W<<" "<<R.size()<<" "<<mark1<<" "<<mark20<<" "<<mark100<<" consecutive";for(auto v:A[idx])cout<<" "<<v;cout<<endl;
 }
 for(auto [a,b]:vector<pair<int,int>>{{0,1},{1,0},{2,3},{3,2}}){
  size_t k=0;U best=LIM+1,ca=0,cb=0;
  for(auto d:A[b]){while(k<A[a].size()&&A[a][k]+144<d)k++;if(k&&d-A[a][k-1]<best){ca=A[a][k-1];cb=d;best=d-ca;}}
  cout<<a<<" "<<b<<" "<<best<<" "<<ca<<" "<<cb<<endl;
 }
}
```
