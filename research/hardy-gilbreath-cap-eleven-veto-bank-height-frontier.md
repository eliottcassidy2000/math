# Cap-eleven veto banks: the exact common budget rises from 10 to 13

This extends [Fermat’s minimum common veto bank](https://github.com/eliottcassidy2000/math/blob/12acec2680b773c5ce96bf6effaa634cb56ad0ab/research/fermat-gilbreath-cap-eleven-minimum-common-veto-bank.js) from Euler’s lift box to the [signed height certificate](https://github.com/eliottcassidy2000/math/blob/4b0b41ef24a81384da2effa4faf4d3052face05c/research/hardy-gilbreath-cap-eleven-signed-height-exclusion.md) (cutoff about \(6.1489\times10^{39}\)). Gauss’s [113/103 exchange](https://github.com/eliottcassidy2000/math/blob/05eb42da3983901be9f796acfaff83078e6a7a85/research/gauss-gilbreath-cap-eleven-sliced-height-extension.js) also works in the signed join: it reduces the preliminary count to 667,778,785 forward and 667,788,582 reverse, while preserving the respective through-139 counts 257,944 and 257,758. No actual prime occurrence is assumed.

## Exact maximum-box census

The bank is restricted to the **16 primes from 149 through 229**. A bank must veto every through-139 candidate in the named direction(s), where a veto is a divisor of any of its marked integers.

| Directions | Minimum size | Number of minimum banks | At least one minimum bank |
|---|---:|---:|---|
| Forward | 12 | 18 | 149,151,157,163,167,179,181,191,193,197,199,229 |
| Reverse | 12 | 13 | 149,151,157,163,167,173,179,181,191,199,223,229 |
| Both | **13** | **11** | 149,151,157,163,167,173,179,181,191,193,199,211,229 |

Exactly five primes occur in every minimum common bank: **149,157,193,199,229**. Each has a candidate with this prime as its *sole* available veto. The new argument also separates necessity within the pool from necessity *among minimizers*: in the reversed orientation alone, 151, 173 and 223 are in all thirteen minimum banks even though none is a sole-veto prime there.

## Exact radius frontier

Let radius \(K\) mean signed lifts \([-K-1,K]\). For each mask \(S\) keep the first radius \(f(S)\) at which an observed candidate has exactly that veto mask. Use sentinel \(10^{22}+1\) if absent. For a proposed bank \(Q\), its first failure is the minimum \(f(S)\) over \(S\subseteq Q^c\), since these and only these candidates miss the bank. The subset minimum transform obtains that first failure for every bank. Maximizing the first-failure radius minus one among banks of a fixed size gives the last valid radius at that budget. The max-radius census counts the banks whose first failure is after the observed box.

| Common bank size | Last valid integer radius in the searched box |
|---:|---:|
| 9 | 815343989135965548818 |
| 10 | 3126982745122950269123 |
| 11 | 4238030889123865555813 |
| 12 | 8059168169522376695939 |
| 13 | at least 10000000000000000000000 |

The exact nine-to-ten transition comes from the forward start whose **only** veto is 229 at lift 815343989135965548819. The later peaks need the joint mask family, not just a first-divisor histogram. All radius and multiplicity statements are finite and relative to this bank, not universal compositeness tests or an advancement of the height cutoff.

## Exact replay

This uses the signed CRT join from the height certificate with the 113/103 exchange, the complete candidate bit masks, and an exact subset minimum transform. Integers representing the lift index fit 128 bits; the larger physical origins are reduced before multiplication.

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
    if(p>47&&p<=113&&p!=103&&p!=109)ps.push_back(p);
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
  vector<Rule> bank;for(auto &m:rules)if(m.p>=149&&m.p<=229)bank.push_back(m);
  assert(bank.size()==16);
  const int U=1<<16; vector<vector<I>> first(2,vector<I>(U,K+1));
  vector<vector<L>> multiplicity(2,vector<L>(U));
  vector<Rule> mid;for(auto& r:rules)if(r.p>=103&&r.p<=139&&r.p!=107&&r.p!=113)mid.push_back(r);assert(mid[0].p==103);
  // Signed n: negative lifts are treated by n'=-n-1826, which exactly reverses Z.
  for(L a:X){
    L h=ml(I(a)*v,B);
    assert((-K-1-a)/A>-B && (K-a)/A<B);
    L low=(-K-1-a)/A; // numerator is negative; truncation is ceil
    L high=(K-a)/A;
    L nc[16]{},coef[16]{}; I n0=base+I(M)*a,step=I(M)*A;
    for(size_t i=0;i<mid.size();i++){nc[i]=mod(n0,mid[i].p);coef[i]=mod(step,mid[i].p);}
    bool permit[103]{};for(int j=0;j<103;j++)permit[j]=mid[0].hit[(nc[0]+coef[0]*j)%103]<0;
    auto scan=[&](L lo,L hi,int r){
      if(lo>hi)return;
      L left=h+lo,right=h+hi;
      for(int q=-1;q<=1;q++){
        L s=max(0LL,left-L(q)*B),t=min(B-1,right-L(q)*B);if(s>t)continue;
        auto b=lower_bound(Y.begin(),Y.end(),s),e=upper_bound(b,Y.end(),t);
        L shift=L(q)*B-h;
        // Make the first check on the sorted residue with a shifted table.
        bool ok[103];for(int j=0;j<103;j++)ok[j]=permit[(j+mod(shift,103))%103];
        raw[r]+=e-b;
        for(;b!=e;b++){
          if(!ok[*b%103])continue;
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
          int mask=0;
          for(int j=0;j<16;j++){auto &p=bank[j];if(p.hit[residue(p.p)]>=0)mask|=1<<j;}
          I mag=r?-k-1:k; multiplicity[r][mask]++;first[r][mask]=min(first[r][mask],mag);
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
  vector<vector<I>> cut=first; cut.emplace_back(U);
  for(int m=0;m<U;m++)cut[2][m]=min(cut[0][m],cut[1][m]);
  for(int r=0;r<3;r++){
    cout<<"V "<<r<<" singletons ";
    for(int j=0;j<16;j++)if(cut[r][1<<j]<=K)cout<<bank[j].p<<":"<<fmt(cut[r][1<<j])<<"/"<<(r<2?multiplicity[r][1<<j]:multiplicity[0][1<<j]+multiplicity[1][1<<j])<<" ";
    cout<<"\n";
    vector<I> e=cut[r];
    for(int b=1;b<U;b<<=1)for(int m=0;m<U;m++)if(m&b)e[m]=min(e[m],e[m^b]);
    vector<I> last(17,-1);vector<int> any(17),forc(17,U-1),count(17);
    for(int q=0;q<U;q++){
      int t=__builtin_popcount((unsigned)q);
      last[t]=max(last[t],e[(U-1)^q]-1);
      if(e[(U-1)^q]>K){if(!count[t])any[t]=q;forc[t]&=q;count[t]++;}
    }
    for(int j=0;j<17;j++){
      if(j>0&&last[j]==last[j-1])continue;
      cout<<"budget "<<j<<" last "<<fmt(last[j])<<" count "<<count[j]<<" sample ";
      if(count[j])for(int b=0;b<16;b++)if(any[j]&(1<<b))cout<<bank[b].p<<" ";
      cout<<" forced ";if(count[j])for(int b=0;b<16;b++)if(forc[j]&(1<<b))cout<<bank[b].p<<" ";
      cout<<"\n";
    }
  }
  return bad[0]||bad[1];
}
```
