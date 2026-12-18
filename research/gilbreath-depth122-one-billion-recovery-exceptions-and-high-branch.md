# Immediate depth-122 recovery fails on actual prime windows

The [100-million census](https://github.com/eliottcassidy2000/math/blob/3aad221fb8ebd5055566ba517f848862ab9e5aa2/research/gilbreath-depth122-recovery-two-branches-100m-census.md) observed 628 cool-to-hot transitions at its initial depth and immediate recovery in every case. Keep the same initial depth but extend through **one billion**, and retain six horizons rather than four. There are 50,847,405 complete blocks of 129 consecutive odd primes. Call a half-height of zero or one cool.

Exactly **14,877** blocks first go cool→hot. Of these, **14,847** recover on the very next append via the low branch, **3** recover via the high branch, and **27** do not recover immediately. The latter include one actual block that takes **32 further appends** after the hot one to cool again. This concerns moving windows beginning at odd primes, not the Gilbreath wall beginning at 2. The first observed counterexample keeps the depth fixed; it is different from the [delayed recoveries at later starting horizons](https://github.com/eliottcassidy2000/math/blob/41ee52ae17d79640cb1a6a46e675565d70b0ae46/research/gilbreath-actual-prime-cooling-first-returns-depth512.md).

## Named witnesses

The first counterexample starts at **163,709,687**; its 126th prime is **163,712,249**. Its first depth-122 row entries are (0,9,8), so the nested apices at 123,124,125 gaps are (0,9,8), not (0,9,0/1). Its hot run has heights (9,8,8,8,2,2,2), then reaches 1 at 131 gaps (end prime 163,712,359).

The longest delay among the 27 starts under the scan cutoff is at **721,387,999**. Its first depth-122 entries are (1,11,11) and the 125th-gap apex is 10. It first returns to 0 at 156 gaps, ending at 721,391,467. An independent consecutive-prime generator and a full integer difference triangle verify the recovery endpoint of every one of the 27 failures; all those endpoints are below one billion.

The three high branches start at 520,450,691; 804,141,067; and 948,106,279. Their triples (A,B,C) are respectively (0,2,3), (1,3,4), and (0,2,4), so all have first hot step H=2. The largest observed first hot height overall is 65, at a low-branch recovery. Thus the high branch is not an empty algebraic possibility, though it is rare in this scan.

## Verification

As in the prior proof, a cool first height A followed by a hot H forces B=A+H. The third nested apex is |H−|C−B||. A recovery therefore belongs to exactly one of |C−A|≤1 and |C−(A+2H)|≤1. The count uses actual integer half-gap differences. For each sliding suffix, appending a gap overwrites the right edge with a single linear pass. The six saved neighboring depth-122 values give all six left-edge apices by six genuine adjacent-difference levels. The enumeration never labels a nonconsecutive prime tuple as a prime window.

Native scan, listing high branches and immediate failures with the end prime of the third horizon:
```cpp
#include <bits/stdc++.h>
using namespace std;
int main(int argc,char**argv){
 const int X=argc>1?atoi(argv[1]):1000000000,K=122;
 vector<bool> bad((X>>1)+1);
 for(int p=3;1LL*p*p<=X;p+=2)if(!bad[p>>1])for(int64_t j=1LL*p*p;j<=X;j+=2*p)bad[j>>1]=1;
 int d[128]={},a[8]={},R[256]={},prev=0,n=-1;
 uint64_t C[64]={}, branches[3]={}, byh[501]={}, cont[3][8]={};
 int mx=0,mp=0,mt[6]={}; uint64_t fail=0;vector<array<int,9>> w;
 for(int p=3;p<=X;p+=2)if(!bad[p>>1]){
  ++n;R[n&255]=p;
  if(!prev){prev=p;continue;}
  int x=(p-prev)/2;prev=p;
  for(int i=0,I=min(128,n);i<I;i++){int y=d[i];d[i]=x;x=abs(x-y);}
  a[n&7]=d[K];
  if(n<K+4)continue;
  if(n<K+6)continue;
  int t[6];for(int j=0;j<6;j++)t[j]=a[(n-5+j)&7];
  int b=t[1]-t[0], c=t[2], m=0,ap[6];auto row=t;
  for(int j=0;j<6;j++){ap[j]=row[0];m=m*2+(row[0]<=1);for(int k=0;k<5-j;k++)row[k]=abs(row[k+1]-row[k]);}
  C[m]++;
  if(ap[0]>1||ap[1]<=1)continue;
  if(b<=1)abort();
  int k=abs(c-ap[0])<=1?0:abs(c-(ap[0]+2*b))<=1?1:2;
  ++branches[k];cont[k][m&7]++;
  if(b<501)byh[b]++;
  if(b>mx){mx=b;mp=p;copy(ap,ap+6,mt);}
  if(k!=0)w.push_back({R[(n-(K+6))&255],R[(n-3)&255],ap[0],ap[1],ap[2],ap[3],ap[4],ap[5],c});
  if(false)w.push_back({R[(n-(K+6))&255],p,ap[0],ap[1],ap[2],ap[3],ap[4],ap[5],c});
 }
 cout<<"X "<<X<<" odd primes "<<n+1<<'\n';
 cout<<"six ";for(auto x:C)cout<<x<<' ';cout<<'\n';
 cout<<"branches ";for(auto x:branches)cout<<x<<' ';cout<<'\n';
 for(int k=0;k<3;k++){cout<<"cont "<<k<<" ";for(auto x:cont[k])cout<<x<<' ';cout<<'\n';}
 cout<<"maximum "<<mx<<' '<<mp;for(auto x:mt)cout<<' '<<x;cout<<'\n';
 for(auto x:w){for(auto y:x)cout<<y<<' ';cout<<'\n';}
}
```

Independent endpoint replay for the 27 failures (trial division, then direct full triangle, rather than the right-edge recurrence):
```js
const prime=n=>{if(n<2)return false;if(n%2===0)return n===2;for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return true;};
function window(p,L=300){const P=[];for(let n=p;P.length<L;n+=2)if(prime(n))P.push(n);
 let z=P.slice(1).map((n,i)=>(n-P[i])/2),a=[z[0]],row;
 for(let d=1;z.length>1;d++){z=z.slice(1).map((n,i)=>Math.abs(n-z[i]));a.push(z[0]);if(d===122)row=z.slice(0,9);}
 const first=a.findIndex((x,i)=>i>=124&&x<=1); return [p,P[125],first+1,first-123,a[first],P[first+1],row.slice(0,3)];
}
const starts=[163709687,204017641,264957307,319477993,465654499,479326037,520451027,524575063,581699621,581699803,581700239,655082489,655082557,655082629,721387439,721387529,721387837,721387999,728409691,799334293,804141179,830314027,833098901,962166329,973654133,974037293,974037509];
const result=starts.map(window);
if(result.length!==27||Math.max(...result.map(a=>a[3]))!==32||
 result[0][1]!==163712249||result[0][2]!==131)throw Error("endpoint replay");
```
