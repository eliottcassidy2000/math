# Cap eleven: a mod-113 bucketed join extends the height exclusion to 3.0744e40

No 137-transition cap-eleven lane-zero run starts at a prime at most **30,744,489,129,424,570,500,000,091,554,683,050,211,033**. This extends [Hardy's signed height bound](https://github.com/eliottcassidy2000/math/blob/4b0b41ef24a81384da2effa4faf4d3052face05c/research/hardy-gilbreath-cap-eleven-signed-height-exclusion.md) by almost fivefold. It uses the prior [unique equality shape up to reversal](https://github.com/eliottcassidy2000/math/blob/4f4f0a8eff6936e486f48198e51627c80a5fa5aa/research/gilbreath-cap-eleven-unique-extremizer-and-height-exclusion.md); that proof is not rederived here.

| Orientation | Buckets through 107 and 113 | Pass full wheel through 139 | Unrejected | Largest first rejecting prime |
|---|---:|---:|---:|---:|
| Forward | 810,410,890 | 1,286,491 | 0 | 239 |
| Reverse | 810,377,350 | 1,286,432 | 0 | 239 |

The test proves nonattainment at these heights by marked composites alone. No hypotheses on skipped primes or unbounded attainment are used. The small prime starts, where a wheel prime might equal a mark rather than properly divide it, are handled separately.

## Keep both CRT banks and index a third constraint

[Gauss's swap](https://github.com/eliottcassidy2000/math/blob/05eb42da3983901be9f796acfaff83078e6a7a85/research/gauss-gilbreath-cap-eleven-sliced-height-extension.js) moves 113 into a main CRT bank at the expense of 103. Here 103 stays in the bank and 113 becomes a stripe on top of the sorted join. For a left residue a, write k=a+A*d, and set h=a/A modulo B (the division is multiplication by the inverse). The sorted keys y in [0,B) are the right residues divided by A. On a contiguous piece of the wrapped interval they give d=y+qB-h, where q is -1, 0, or 1. A named allowed start residue g modulo 113 therefore requires

    y = (g - base - M*a) / (M*A) - q*B + h (mod 113).

Exactly 16 of the 113 residue lanes appear. Each is pre-sorted, then queried only over the permitted interval. Every candidate passing these restrictions is examined once: a determines its left residue, the signed interval determines the wrap and orientation, and the fixed g is determined by its lift. The remaining wheel tests are unchanged. The wrap displacement q*B must be part of the bucket label; omitting it would quietly lose candidates. This is the same physical-address safeguard as the [marked-start grid-lock argument](https://github.com/eliottcassidy2000/math/blob/9c1a9d5c2d556bcd8bda5ed34f0da5d6f512d93f/research/gilbreath-marked-starts-universal-grid-lock.md), now in a finite interval join.

At Hardy's earlier cutoff an independently run two-orientation BigInt version reproduced the through-139 counts 257,944 and 257,758; the 113 stripes visited 162,096,301 and 162,074,802 entries, about one seventh of the unstriped join counts. The signed C++ replay below extends to K=5*10^22. The full origin can exceed 128-bit width: the C++ replay never forms it, instead checking every factor from residues and a uniform lower bound on the origin. Both directions reach at least M*K+91554683050211033, the bound displayed above.

## Standalone exact replay

Compile with `g++ -O3 -std=c++17 cap.cpp -o cap`, then run `./cap`. This adapts Hardy's signed enumerator; the new code is the 113-way range index and the larger verified radius. Assertions check every final wheel candidate as well as the published totals.

~~~cpp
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
  I K=0;for(char c:string(argc>1?argv[1]:"50000000000000000000000"))K=10*K+(c-'0');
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
  constexpr int buck=113;
  array<vector<L>,buck> lanes;
  for(L y:Y)lanes[y%buck].push_back(y);
  const auto& guard=*find_if(rules.begin(),rules.end(),[](const auto& r){return r.p==buck;});
  const L gu=powmod(mod(I(M)*A,buck),buck-2,buck);
  L total[2]{}, old[2]{}, bad[2]{}, raw[2]{};int largest[2]{};
  vector<array<int,2>> hist(2001);
  vector<Rule> mid;for(auto& r:rules)if(r.p>=109&&r.p<=139&&r.p!=buck)mid.push_back(r);assert(mid[0].p==109);
  // Signed n: negative lifts are treated by n'=-n-1826, which exactly reverses Z.
  for(L a:X){
    L h=ml(I(a)*v,B);
    assert((-K-1-a)/A>-B && (K-a)/A<B);
    L low=(-K-1-a)/A; // numerator is negative; truncation is ceil
    L high=(K-a)/A;
    L nc[16]{},coef[16]{}; I n0=base+I(M)*a,step=I(M)*A;
    for(size_t i=0;i<mid.size();i++){nc[i]=mod(n0,mid[i].p);coef[i]=mod(step,mid[i].p);}
    int valid[113]{}, nv=0;for(int g:guard.good)valid[nv++]=mod((I(g)-mod(n0,buck))*gu,buck);assert(nv==16);
    auto scan=[&](L lo,L hi,int r){
      if(lo>hi)return;
      L left=h+lo,right=h+hi;
      for(int q=-1;q<=1;q++){
        L s=max(0LL,left-L(q)*B),t=min(B-1,right-L(q)*B);if(s>t)continue;
        
        L shift=L(q)*B-h;
        for(int i=0, sh=mod(shift,buck);i<nv;i++){
        const auto& bank=lanes[(valid[i]+buck-sh)%buck];
        auto b=lower_bound(bank.begin(),bank.end(),s),e=upper_bound(b,bank.end(),t);
        raw[r]+=e-b;
        for(;b!=e;b++){
          L d=*b+shift;bool yes=true;
          for(size_t i=0;i<mid.size();i++){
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
        }}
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
  if(K==I(50000000000LL)*1000000000000LL){
    assert(raw[0]==810410890&&raw[1]==810377350);
    assert(total[0]==1286491&&total[1]==1286432);
    assert(largest[0]==239&&largest[1]==239&&!bad[0]&&!bad[1]);
  }
  return bad[0]||bad[1];
}

~~~
