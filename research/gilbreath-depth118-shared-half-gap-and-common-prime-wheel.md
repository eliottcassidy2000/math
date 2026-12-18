# Depth 118: the first shared next half-gap and its common prime wheel

The [four parity-matched terminal tapes](https://github.com/eliottcassidy2000/math/blob/2a451eda591b409db59abef83396b9379a20c7db/research/erdos-gilbreath-depth118-parity-alias-terminal-first-input.md) have very different first successful next half-gaps. A different question is whether **one identical additional half-gap** makes both compared tapes finish at 0 or 1, and whether the two offset patterns then admit the **same** translated start at the level of prime wheels.

For the four-mark step-30/+26 and step-210/+54 tapes:
- The first common integer success is **787,607,532**. It is the only common input through one billion. The step-30 tape passes the offset wheel there, but the step-210 tape is vetoed by **5 and 11**.
- The next common success is 1,712,332,570; it fails the step-30 wheel at 3 and the step-210 wheel at 23.
- The first successful input with **one common admissible starting residue at each prime** is **1,712,336,598**. Both heights are 1. Through ten billion there are **40** common integer-success inputs, exactly **five** of which pass this union wheel. The other four are 2,293,962,678; 2,696,274,498; 3,641,795,280; and 9,942,671,160.

For the six-mark step-30/+306 and step-210/+210 tapes there is **no common successful input through 100 trillion**, even before imposing a wheel. At that cutoff the separate inverse sets have 2,834,570 and 4,159,540 disjoint intervals respectively. Separate existence is not simultaneous existence.

## Exact interval and wheel operations

Forward images of the integer cap [0,X] are intervals, because each fold |x−b| moves by one between adjacent inputs. At the last fold retain the intersection with {0,1}; then reverse through the folds using intervals (b−[l,r]) and (b+[l,r]), clipping to the forward images. For ordered input intervals the reflected list becomes ordered on reversing it; it lies on the left of b, followed by the untranslated-order list on the right. So each reverse step needs only one ordered merge, not a sort or an input-height scan. Finally intersect the two ordered sets within the original cap. Each table records actual integer inputs, not approximate real intervals.

For a candidate x, append twice x as the full gap on each tape, preserving the old left origin. Take the union of both resulting integer-offset sets. A shared prime-wheel start exists exactly when the union misses at least one residue at every prime: missed residues can be negated and combined by CRT at all relevant primes; larger primes cannot be covered by this finite set. Separate offset admissibility need not imply a shared start. No wheel test proves that any actual translates in this construction are prime, and the original prime-2 wall remains open.

## Exact replay (GCC/Clang, C++17)

```cpp
#include <bits/stdc++.h>
using namespace std;using Z=__int128_t;using I=pair<Z,Z>;using V=vector<I>;
Z ab(Z a){return a<0?-a:a;}
V inv(const vector<Z>& v,Z X){
 V F={{0,X}};for(Z b:v){auto [l,u]=F.back();F.emplace_back(l<=b&&b<=u?0:min(ab(l-b),ab(u-b)),max(ab(l-b),ab(u-b)));}
 auto [l,u]=F.back();V R;if(l<=1)R.emplace_back(l,min(u,Z(1)));
 for(int i=(int)v.size()-1;i>=0&&!R.empty();i--){
  Z b=v[i];auto [l,u]=F[i];V S;S.reserve(R.size()*2);
  auto put=[&](Z x,Z y){x=max(x,l);y=min(y,u);if(x>y)return;if(S.size()&&x<=S.back().second+1)S.back().second=max(S.back().second,y);else S.emplace_back(x,y);};
  for(auto j=R.rbegin();j!=R.rend();j++)put(b-j->second,b-j->first);
  for(auto [x,y]:R)put(b+x,b+y);R.swap(S);
 }
 return R;
}
V meet(const V&A,const V&B){
 size_t a=0,b=0;V Zs;while(a<A.size()&&b<B.size()){
  auto [l,r]=A[a];auto [x,y]=B[b];if(max(l,x)<=min(r,y))Zs.emplace_back(max(l,x),min(r,y));if(r<y)a++;else b++;
 }return Zs;
}
vector<int> wheel(vector<Z> A,int h,int D,int s,Z x){
 Z last=A.back();for(int i=0;i<h;i++)A.push_back(last+s+i*D);A.push_back(A.back()+2*x);
 vector<int> ret;for(int p=2;p<=(int)A.size();p++){bool prime=true;for(int q=2;q*q<=p;q++)if(p%q==0)prime=false;
  if(!prime)continue;
  set<int> S;for(Z a:A)S.insert((a%p+p)%p);if((int)S.size()==p)ret.push_back(p);
 }return ret;
}

vector<Z> adv(const vector<Z>& v,Z g){vector<Z>a{g};for(Z b:v)a.push_back(ab(a.back()-b));return a;}
vector<Z> append(const vector<Z>& old,int h,int D,int s,Z x){
 vector<Z>a=old;for(int i=0;i<h;i++)a.push_back(old.back()+s+i*D);
 a.push_back(a.back()+2*x);return a;
}
vector<int> bad(const vector<Z>& a){
 vector<int> out;for(int p=2;p<=(int)a.size();p++){
  bool is=true;for(int q=2;q*q<=p;q++)if(p%q==0)is=false;
  if(!is)continue;set<int> s;for(Z x:a)s.insert((x%p+p)%p);if((int)s.size()==p)out.push_back(p);
 }return out;
}
int main(){
 string w="010000010000111101010010100110101011011010110110110101011010001001110011010110010000010011010101001101110110010000010";
 set<int> F={108,107,89,88,68,67,51,49,48,47,44,43,41,2};
 Z H=(Z(1)<<118)+1,E=0,x=0;vector<Z> old{2*H,x};
 for(int i=0;i<(int)w.size();i++){
  int p=117-i;Z d=Z(1)<<p;
  H+=(w[i]=='1'?1:-1)*(d+E);if(H<=0)abort();
  x-=2*H;old.push_back(x);if(F.count(p))E+=d;
 }
 reverse(old.begin(),old.end());vector<Z> base;
 for(int i=1;i<(int)old.size();i++)base=adv(base,(old[i]-old[i-1])/2);
 auto use=[&](int h,int D,int s){auto a=base;for(int i=0;i<h;i++)a=adv(a,(i?D:s)/2);return a;};
 for(int h:{4,6}){
  int s=h==4?26:306,t=h==4?54:210;
  auto A=use(h,30,s),B=use(h,210,t);
  Z X=h==4?10000000000LL:100000000000000LL;
  auto U=inv(A,X),Vv=inv(B,X),I=meet(U,Vv);
  if(h==6){if(U.size()!=2834570||Vv.size()!=4159540||I.size())abort();continue;}
  if(U.size()!=513568||Vv.size()!=75092||I.size()!=40||I[0]!=make_pair(Z(787607532),Z(787607532)))abort();
  if(bad(append(old,4,30,26,787607532))!=vector<int>{}||
     bad(append(old,4,210,54,787607532))!=vector<int>{5,11})abort();
  vector<long long> good;int hits=0;
  for(auto [l,u]:I)for(Z x=l;x<=u;x++){
   hits++;auto a=append(old,h,30,s,x),b=append(old,h,210,t,x);
   a.insert(a.end(),b.begin(),b.end());sort(a.begin(),a.end());a.erase(unique(a.begin(),a.end()),a.end());
   if(bad(a).empty()){
    if(adv(A,x).back()!=1||adv(B,x).back()!=1)abort();
    good.push_back((long long)x);
   }
  }
  if(hits!=40||good!=vector<long long>{1712336598LL,2293962678LL,2696274498LL,3641795280LL,9942671160LL})abort();
 }
 cout<<"Both joint apertures and the shared wheel verified.\n";
}

```
