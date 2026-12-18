# Spacing-150 Gilbreath marks: exact prime veto ceilings through 100 trillion

The [unrestricted two-orientation search through 10 trillion](https://github.com/eliottcassidy2000/math/blob/b0918e33b10f18bc0ebde9056340327b13f8acfb/research/weil-gilbreath-cap42-spacing150-unrestricted-scan-1e13.md) extends tenfold. Neither orientation has all sixteen marked sites prime at any start 2≤n≤10¹⁴. No digit, histogram, suffix, guard, or consecutiveness restriction was imposed in the scan. In addition, the **sharp least-prime veto ceilings** for this entire range are **1,471,681 forward** and **169,891 reflected**.

For a start with some composite marked value, its least-prime veto is the smallest prime appearing as a **proper** divisor of any marked value. A ceiling is the maximum over the search range. Here are the independent interval totals. The counts after prime 31, 97, and 997 retain all sixteen marks.

| Start interval | Orientation | After 31 | After 97 | After 997 | All marked prime | Sharp veto |
|---|---|---:|---:|---:|---:|---:|
| 32 through 10¹³ | forward | 22,616,606 | 377,481 | 558 | 0 | 22,787 |
| 32 through 10¹³ | reflected | 22,616,535 | 378,908 | 585 | 0 | 32,353 |
| 10¹³+1 through 10¹⁴ | forward | 203,549,588 | 3,404,837 | 5,090 | 0 | 1,471,681 |
| 10¹³+1 through 10¹⁴ | reflected | 203,549,600 | 3,403,339 | 4,981 | 0 | 169,891 |

The sharp forward start is 11,421,938,464,679, where offset 152 gives 1,471,681·7,761,151. The sharp reflected start is 33,080,312,643,517, where offset 94 gives 169,891·194,714,921. The search checks **every** mark for smaller factors at these starts, not just the displayed factorizations. Small starts 2≤n≤31 were directly checked in the earlier scan; if a mark is composite there, its least factor is below these ceilings. The independent JavaScript wheel plus a base-two failure test returned the same six wheel counts for the new interval and independently excluded all remaining words.

The compiled replay enumerates the 453,600 CRT classes modulo 200,560,490,130 in each orientation. It checks the wheel through 997, then uses strong witnesses only to seed an upper bound on the least veto. A second exact trial pass through **all** marks corrects the ceiling even if a composite happened to pass every strong test. If no finite bound is found, exact trial division has certified every mark. A compilation with `c++ -std=c++17 -O3` runs the new interval by default; pass `32 10000000000000` for the old interval. The columns printed are orientation, CRT class count, the three wheel counts, number of all-marked-prime starts, sharp ceiling, and one maximizing start.

These are finite cutoffs for the fixed spacing-150 board and its reflection. The separate [conditional CRT guard](https://github.com/eliottcassidy2000/math/blob/be1c096b64aeef86250494978f0f9071c2866e32/research/littlewood-gilbreath-cap42-spacing150-exact-guard-ceiling-89.md) and the six-chunk coverage veto answer different questions. This proves neither absence above 10¹⁴ nor the nonexistence of other spacings.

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
int main(int argc,char**argv){
U lo=10000000000001ULL,hi=100000000000000ULL;if(argc>2){lo=stoull(argv[1]);hi=stoull(argv[2]);}
auto P=ps(10000001);if(hi+294>10000001ULL*10000001ULL)return 1;
vector<int> H={0,2,42,54,68,80,120,144,150,152,194,200,222,228,270,294};
for(int orient=0;orient<2;orient++){
 if(orient){for(int &h:H)h=294-h;reverse(H.begin(),H.end());}
 vector<vector<char>> good;
 for(int p:P){if(p>997)break;good.emplace_back(p,1);for(int h:H)good.back()[(p-h%p)%p]=0;}
 U W=1;vector<U> R={0};int j=0;
 for(;P[j]<=31;j++){int p=P[j];vector<U>S;for(U u:R)for(int h=0;h<p;h++){U t=u+h*W;if(good[j][t%p])S.push_back(t);}W*=p;R=move(S);}
 U after31=0,after97=0,after997=0,surv=0,cap=0,capstart=0;
 int i97=upper_bound(P.begin(),P.end(),97)-P.begin();
 for(U z=lo/W*W;z<=hi;z+=W)for(U a:R){
 U n=z+a;if(n<lo||n>hi)continue;after31++;
 int i=j;for(;i<i97&&good[i][n%P[i]];i++){}if(i<i97)continue;after97++;
 for(;i<int(good.size())&&good[i][n%P[i]];i++){}if(i<int(good.size()))continue;after997++;
 U least=hi+295;
 for(int h:H){U v=n+h;if(mr(v))continue;for(int p:P){if(U(p)>=least||U(p)*p>v)break;if(v%p==0){least=p;break;}}}
 for(int h:H){U v=n+h;for(int p:P){if(U(p)>=least||U(p)*p>v)break;if(v%p==0){least=p;break;}}}
 if(least==hi+295){bool consecutive=1;for(int h=0;h<=294;h+=2){if((h>144&&h<150)||binary_search(H.begin(),H.end(),h))continue;U v=n+h;bool prime=1;for(int p:P){if(U(p)*p>v)break;if(v%p==0){prime=0;break;}}if(prime){consecutive=0;break;}}cout<<"all marked "<<n<<" consecutive "<<consecutive<<endl;surv++;continue;
 }
 if(least>cap){cap=least;capstart=n;}
 }
 cout<<orient<<" "<<R.size()<<" "<<after31<<" "<<after97<<" "<<after997<<" "<<surv<<" "<<cap<<" "<<capstart<<endl;
}}
```
