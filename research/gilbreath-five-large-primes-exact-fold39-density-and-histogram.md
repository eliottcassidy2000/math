# Exact five-prime density and value distribution at fold 39

Continue the [four-prime density calculation](https://github.com/eliottcassidy2000/math/blob/e5cad90e478ed6aa273f65826822a7cf785edd4e/research/ramanujan-gilbreath-four-defect-density-law-at-fold39.md) on the 7# wheel. For **exactly five** distinct added primes q>99, set t_q=1/(q−1), with e_j the elementary symmetric sums in the five t values. Condition on the starting old-wheel site surviving, so that the fraction is measured along the surviving-site index:

| Fold-39 value | Exact density |
| ---: | ---: |
| 4 | 2e4 − 20e5 |
| 6 | 170e5 |
| 8 | 30e5 |
| 10 | 5e5 |
| All nonbinary values | **2e4 + 185e5** |

In particular 10 really occurs for every such five-prime bank, and no value above 10 occurs in the periodic tail at fold 39. This is not a claim about consecutive actual primes.

## Which sites must be counted

There are 48 old phases, equiprobable even after conditioning on the starting site surviving. Index the starting site 0 and look through index 45; a cell at fold 39 uses the first 41 surviving sites. Any added prime above 101 hits at most one of the 46 slots because the maximum span is 202 and all differences are even. For q=101 the only possible collision is 0 with 45 (the exact max for 44 gaps is 198). After conditioning on slot 0 surviving, slot 45 is then unavailable to 101. This changes nothing in the exact five-prime test: if the other four primes hit, the first 45 slots still contain the necessary 41 survivors, so a hypothetical extra hit at slot 45 cannot affect the outcome. This justifies using the same one-hit law for every q>99. At each of the 45 positive positions a prime has probability t_q of making its one hit, and the no-hit probability is 1−45t_q. Independence across primes is exact by CRT, not an independence assumption about gaps.

With four distinct deleted slots the only bad masks are the four already listed in the source. With five distinct deleted slots the fifth can fall inside or outside the actual dependency window:

- If slot 45 survives, a five-deletion set is a 5-subset of indices 1 through 44. The exact histogram over all 48 phases is **160,68,12,2** for values **4,6,8,10** respectively.
- If slot 45 is deleted, the earlier window sees four deletions and gives precisely one additional size-five mask for each of the four previous bad masks. These add four to the value-4 census, giving **164,68,12,2**.

## Count assignments, not just deleted masks

Exactly four primes hitting slots must hit a bad four-slot mask bijectively. This contributes (4·4!/48) times the order-four sum with the fifth prime absent, namely 2e4−450e5, all at value 4. If all five primes hit but only four distinct sites are deleted, one slot receives two primes. The number of surjections onto four named slots is 4!·binom(5,2), so the four bad four-slot masks now contribute **20e5** at value 4. This is a genuine collision contribution, not a five-deletion pattern. For five distinct slots each mask has 5! assignments, adding e5·(5!/48) times the displayed histogram. This proves the formulas.

The same coefficients give the expansion through fifth order for any finite or summable infinite extra-prime bank: take t_q=1/(q−1) and add O(e6) to each formula. To see this, couple the exceptional q=101 hit at slot 45 to an idle choice; it cannot change the output unless at least five other primes hit within slots 1..44. A union bound controls six local hits by 45^6 e6. For the exactly-four-hit term, expand the no-hit product through its linear term with the quadratic Bonferroni remainder. For the exactly-five-hit term the constant term has a first-order union-bound remainder. Each error is a constant times e6 since designated primes and extra hits are disjoint. The existence of the full density for a summable infinite bank follows by truncation: deleting one survivor changes at most 41 anchored 40-gap windows, so the reciprocal-sum tail controls the discrepancy.

## Exact replay

A five-set wholly inside the actual dependency leaves exactly 41 of the first 46 old sites. Generate that 40-gap row and fold it 39 times. Reflection sends phase i to 2−i modulo 48 and each deleted index a to 45−a; reversal commutes with the apex. Pair those candidates (on the two fixed phases pair the masks by lex order). The 52,128,384 windows below are the full count with the symmetry multiplicity, not a sampled prefix.

```cpp
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <utility>
#include <vector>
using namespace std;
static inline int apex(unsigned char* a) {
  for(int n=39;n;n--)for(int j=0;j<n;j++) a[j]=abs(int(a[j])-int(a[j+1]));
  return a[0];
}
int main(){
 vector<int> g={2};
 for(int p:{3,5,7}) {vector<int> b;int s=1,v=0;for(int j=0;j<p;j++)for(int x:g){v+=x;s=(s+x)%p;if(s){b.push_back(v);v=0;}}g=b;}
 long long counts[48][256]={},total=0;
 int mx45=0,mx44=0,mirrors=0;
 for(int i=0;i<48;i++){
  int s=0;for(int j=0;j<44;j++)s+=g[(i+j)%48];mx44=max(mx44,s);s+=g[(i+44)%48];mx45=max(mx45,s);
  int k=(50-i)%48;
  if(i>k)continue;
  if(i==k)mirrors++;
  for(int a=1;a<=40;a++)for(int b=a+1;b<=41;b++)for(int c=b+1;c<=42;c++)for(int d=c+1;d<=43;d++)for(int e=d+1;e<=44;e++){
   if(i==k&&pair{a,b}>pair{45-e,45-d})continue;
   if(i==k&&pair{a,b}==pair{45-e,45-d}&&c>45-c)continue;
   int del[6]={a,b,c,d,e,46},x=0,s=0,y=0;unsigned char row[40];
   for(int j=1;j<=45;j++){
    s+=g[(i+j-1)%48];
    if(j==del[x]){x++;continue;}
    row[y++]=s;s=0;
   }
   int v=apex(row);counts[i][v]++;counts[k][v]++;total+=2;
  }
 }
 cout<<"windows "<<total<<" spans "<<mx44<<","<<mx45<<" fixed "<<mirrors<<"\n";
 long long val[256]={};
 for(int i=0;i<48;i++){int t=0;for(int v=3;v<256;v++){val[v]+=counts[i][v];t+=counts[i][v];}if(t)cout<<i<<":"<<t<<" ";}
 cout<<"\n";for(int v=3;v<256;v++)if(val[v])cout<<v<<":"<<val[v]<<" ";cout<<"\n";
}

```
