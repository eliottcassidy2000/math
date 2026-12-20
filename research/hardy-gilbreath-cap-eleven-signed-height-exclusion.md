# Cap eleven: the two equality orientations share one signed height sieve

Using [Euler's equality-frontier enumeration](https://github.com/eliottcassidy2000/math/blob/4f4f0a8eff6936e486f48198e51627c80a5fa5aa/research/gilbreath-cap-eleven-unique-extremizer-and-height-exclusion.md) (uniqueness up to reversal), no 137-transition cap-eleven lane-zero run starts at a prime at most **6,148,897,825,884,914,100,000,091,554,683,050,211,033** (about \(6.1489\times 10^{39}\)). The proof excludes even all-marked primality, so no skipped-prime test is needed. This independently reproduces the through-139 counts of [Euler's prior replay](https://github.com/eliottcassidy2000/math/blob/daaae541b6e831d9aa3c6590c923216e16749159/research/euler-gilbreath-cap-eleven-height-times-ten.js) and extends its lift range tenfold. The equality-frontier enumeration itself is an input, not a new replay here.

| Orientation | Initial CRT interval join | Pass all odd primes through 139 | In Euler’s prior lift box | Unrejected | Largest first rejecting prime |
|---|---:|---:|---:|---:|---:|
| Forward | 1,144,698,968 | 257,944 | 25,759 | 0 | 229 |
| Reverse | 1,144,691,712 | 257,758 | 25,918 | 0 | 229 |

Write \(M=614889782588491410\), \(b=523335099538278551\), and \(c=91554683050211033\). The mark set \(Z\) has span \(1826\). The forced initial residues give \(b+c+1826=M\), so a negative forward lift \(n=b+Mk\) becomes a positive reversed origin \(-n-1826=c+M(-k-1)\). Thus a single CRT bank covers both directions on \(-K-1\le k\le K\), with \(K=10^{22}\). Mark divisibility is preserved under the sign reversal. All positive origins at most 47 are checked separately for both orientations so a mark equal to a small sieve prime is not discarded. Reduction through 47 alone forces all subsequent origins above \(9\times10^{16}\), where every computed divisor is a proper divisor. Euler's final uniqueness reduction uses the wheel through 53, so the replay independently checks every odd-prime start at most 53 against its actual consecutive gaps. Start 2 has no integer first half-gap. For larger starts, divisors from the uniqueness wheel are always proper.

The CRT join partitions primes 53 to 107 into two groups with products \(A,B\). For each left residue \(a\), write \(k=a+Ad\). The allowable right residues are sorted after multiplying by \(A^{-1}\bmod B\). The allowed interval in \(d\) becomes a translated interval in that list; split at the modular wrap. Subsequent filters through 139 are applied in the lift coordinates, and every accepted residue is cross-checked by direct divisibility. The test never needs to store the full candidate origin in a 128-bit integer.

The displayed common cutoff is \(MK+c\). The signed certificate in fact reaches \(MK+b\) forward and \(MK+c\) in reverse. This is a finite marked-height exclusion; it does not rule out attainment at larger heights, establish the unrestricted Gilbreath claim, or improve the separate [CRT adjacency guard](https://github.com/eliottcassidy2000/abstract-structures/blob/ff7a9f6072ca35db2a542006ebb4ec8cf445dbbc/abstract-concepts/gilbreath-cap-eleven-small-prime-adjacency-guard.md).

## Standalone replay (C++17 with 128-bit integers)

```cpp
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <vector>
using namespace std;
using I=__int128_t; using L=long long;
const vector<int> Z={0,20,42,56,62,66,68,90,98,108,116,138,140,150,168,188,206,210,228,248,270,278,300,320,338,348,350,366,380,396,398,408,410,432,440,462,476,482,486,492,506,528,536,558,578,600,608,630,650,668,678,696,716,738,746,768,788,810,812,822,830,852,860,870,878,900,902,912,920,942,956,962,966,968,990,992,996,1008,1028,1050,1052,1068,1070,1092,1106,1122,1136,1158,1160,1182,1190,1200,1208,1230,1232,1242,1250,1272,1286,1308,1316,1326,1328,1350,1370,1388,1392,1410,1430,1442,1446,1448,1470,1472,1476,1482,1496,1518,1526,1536,1538,1560,1580,1602,1616,1622,1626,1628,1650,1652,1662,1680,1700,1718,1722,1740,1760,1778,1788,1806,1826};
int mod(I a,int p){int r=a%p;return r<0?r+p:r;}
L ml(I a,L p){L r=a%p;return r<0?r+p:r;}
L powmod(L a,L k,L p){L x=1;for(;k;k/=2,a=ml(I(a)*a,p))if(k%2)x=ml(I(x)*a,p);return x;}
bool prime(int n){if(n<2)return false;for(int d=2;d*d<=n;d++)if(n%d==0)return false;return true;}
string fmt(I x){if(x<0)return "-"+fmt(-x);string a;do{a+='0'+x%10;x/=10;}while(x);reverse(a.begin(),a.end());return a;}
int main(int argc,char** argv){
  I K=0;for(char c:string(argc>1?argv[1]:"10000000000000000000000"))K=10*K+(c-'0');
  L M=1,base=0;
  struct Rule {int p; vector<int> good,hit;};
  vector<Rule> rules;vector<int> ps;
  for(int p=2;p<=2000;p++)if(prime(p)){
    vector<int> hit(p,-1),good;
    for(int z:Z) hit[mod(-z,p)]=z;
    for(int a=0;a<p;a++)if(hit[a]<0)good.push_back(a);
    assert(good.size()>0);
    if(p<=47){assert(good.size()==1);while(base%p!=good[0])base+=M; M*=p;}
    rules.push_back({p,good,hit});
    if(p>47&&p<=107)ps.push_back(p);
  }
  assert(base==523335099538278551LL && M==614889782588491410LL);
  for(int n=2;n<=47;n++)if(prime(n))for(int r=0;r<2;r++){
    bool bad=false;for(int z:Z)if(!prime(n+(r?1826-z:z))){bad=true;break;}assert(bad);
  }
  // The uniqueness input uses sieving through 53. Check starts at those primes
  // by their actual consecutive gaps, not by residue exclusion.
  for(int n=3;n<=53;n+=2)if(prime(n)){
    int current=n,last=-1,count=0;
    vector<int> gaps;
    for(int i=0;i<140;i++){
      int j=current+2;while(!prime(j))j+=2;
      int gap=(j-current)/2;if(gap>11)break;gaps.push_back(gap);current=j;
      if(i>=2){
        int v=abs(abs(gaps[i-2]-gaps[i-1])-abs(gaps[i-1]-gaps[i]));
        if(v%3 || v==last)break;
        last=v;count++;
      }
    }
    assert(count<138);
  }
  auto make=[&](int lo,int hi){
    L m=1;vector<L> a{0};
    for(int i=lo;i<hi;i++){
      int p=ps[i]; const auto& R=*find_if(rules.begin(),rules.end(),[&](auto& r){return r.p==p;});
      L u=powmod(M%p,p-2,p);vector<int> s;for(int r:R.good)s.push_back(mod(I(r-base)*u,p));
      L inv=powmod(m%p,p-2,p);
      vector<L> b;b.reserve(a.size()*s.size());
      for(L x:a)for(int y:s)b.push_back(x+m*mod(I(y-x)*inv,p));a.swap(b);m*=p;
    }
    return pair{m,a};
  };
  auto [A,X]=make(0,8); auto [B,Y]=make(8,ps.size());
  // Invert A modulo each prime of B, then combine by CRT via Euler's totient.
  L phi=1;for(size_t i=8;i<ps.size();i++)phi*=ps[i]-1;
  L v=powmod(A%B,phi-1,B);assert(ml(I(v)*A,B)==1);
  for(auto& y:Y)y=ml(I(v)*y,B);sort(Y.begin(),Y.end());
  assert(adjacent_find(Y.begin(),Y.end())==Y.end());
  L total[2]{}, old[2]{}, bad[2]{}, raw[2]{};int largest[2]{};
  vector<array<int,2>> hist(2001);
  vector<Rule> mid;for(auto& r:rules)if(r.p>=109&&r.p<=139)mid.push_back(r);assert(mid[0].p==109);
  // Signed n: negative lifts are treated by n'=-n-1826, which exactly reverses Z.
  for(L a:X){
    L h=ml(I(a)*v,B);
    assert((-K-1-a)/A>-B && (K-a)/A<B);
    L low=(-K-1-a)/A; // numerator is negative; truncation is ceil
    L high=(K-a)/A;
    L nc[16]{},coef[16]{}; I n0=base+I(M)*a,step=I(M)*A;
    for(size_t i=0;i<mid.size();i++){nc[i]=mod(n0,mid[i].p);coef[i]=mod(step,mid[i].p);}
    bool permit[109]{};for(int j=0;j<109;j++)permit[j]=mid[0].hit[(nc[0]+coef[0]*j)%109]<0;
    auto scan=[&](L lo,L hi,int r){
      if(lo>hi)return;
      L left=h+lo,right=h+hi;
      for(int q=-1;q<=1;q++){
        L s=max(0LL,left-L(q)*B),t=min(B-1,right-L(q)*B);if(s>t)continue;
        auto b=lower_bound(Y.begin(),Y.end(),s),e=upper_bound(b,Y.end(),t);
        L shift=L(q)*B-h;
        // Make the first check on the sorted residue with a shifted table.
        bool ok[109];for(int j=0;j<109;j++)ok[j]=permit[(j+mod(shift,109))%109];
        raw[r]+=e-b;
        for(;b!=e;b++){
          if(!ok[*b%109])continue;
          L d=*b+shift;bool yes=true;
          for(size_t i=1;i<mid.size();i++){
            int p=mid[i].p;
            int res=(nc[i]+coef[i]*(d%p))%p;if(res<0)res+=p;
            if(mid[i].hit[res]>=0){yes=false;break;}
          }
          if(!yes)continue;
          I k=a+I(A)*d; auto residue=[&](int p){return mod(I(base)+(M%p)*mod(k,p),p);}; assert((k<0)==bool(r));
          assert(k>=-K-1&&k<=K);
          for(auto& m:rules){if(m.p>139)break;assert(m.hit[residue(m.p)]<0);}
          total[r]++;I oldk=I(1000000000)*1000000000000LL;
          if(k>=-oldk-1&&k<=oldk) old[r]++;
          int witness=0;
          for(auto& m:rules)if(m.p>139){
            int z=m.hit[residue(m.p)];if(z<0)continue;
            assert(r?M-base-z>m.p:base+z>m.p);witness=m.p;break;
          }
          if(witness){largest[r]=max(largest[r],witness);hist[witness][r]++;}
          else {bad[r]++;cout<<"surviving lift "<<r<<" "<<fmt(k)<<"\n";}
        }
      }
    };
    scan(low,-1,1);scan(0,high,0);
  }
  for(int r=0;r<2;r++){
    cout << "orientation "<<r<<" preliminary "<<raw[r]<<" through139 "<<total[r]
      <<" old_range "<<old[r]<<" remaining "<<bad[r]<<" largest "<<largest[r]<<"\n";
    for(int p=0;p<=2000;p++)if(hist[p][r])cout<<p<<":"<<hist[p][r]<<" ";cout<<"\n";
  }
  cout<<"lift radius "<<fmt(K)<<"\n";
  assert(old[0]==25759&&old[1]==25918);
  if(K==I(10000000000LL)*1000000000000LL)
    assert(total[0]==257944&&total[1]==257758&&largest[0]==229&&largest[1]==229);
  return bad[0]||bad[1];
}
```
