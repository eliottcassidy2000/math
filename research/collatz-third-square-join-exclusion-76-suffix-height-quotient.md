# Third fixed-pair square join excluded through 78: suffix height on the same residue

A third fresh raw-square join from a smaller positive source is excluded through **78 inverses on the entire initial repeated 110 ascent** of the genuine fixed (32,32) pair, for every rung $k\ge7$. The original pair still survives. The [75 certificate](https://github.com/eliottcassidy2000/math/blob/620c27929ee902fe355287ad7da7a5915aabfd71/research/collatz-third-square-join-early-landings-shared-56-state-bank.md) covers lower lengths. The [later-block scan through 86](https://github.com/eliottcassidy2000/math/blob/785cae276a445de7bd798f9751038a98e9ed9a19/research/collatz-third-join-exclusion-76-away-from-landing-four.md) and [landing-5 scan through 86](https://github.com/eliottcassidy2000/math/blob/c555a67a59a2ec3f92e32823201b5240490b5cb8/research/collatz-landing-five-excluded-through-86.md) cover every landing except 4. This note exhausts that one remaining landing at lengths 76–78. No table seam is required. This is not a result about other pairs or Collatz descent.

## Two implementation changes with exact scope

At landing 4 the normalized current residue is $z\equiv c/3^h\bmod2^{16}$ (the seed term vanishes). The terminal raw sum requires $z-7$ to be square in this register. Let $H(n,z)$ be the maximum number of odd inverses among suffixes of length n taking z to an accepting terminal residue, temporarily ignoring ternary legality. This is a one-step DP under $z\mapsto2z$ and $z\mapsto(2z-1)/3$; the second map adds one to the score. Use the $H$ for the **same** residue as the current prefix. An allowed tape of total length L needs $27\,2^L<16\cdot3^{h_{\rm total}}$ by the [affine height test](https://github.com/eliottcassidy2000/math/blob/fac9dd3cedb92a8b33d7832809c85f8493f7000c/research/collatz-third-fresh-square-join-exclusion-69.md). Equality is impossible at this named landing for these horizons (the exponents of 2 differ). If even $h+H(n,z)$ fails, prune the prefix. The number of odd steps is being optimized only over suffixes passing the square-residue condition, as proposed in the [shared-boundary transfer](https://github.com/eliottcassidy2000/math/blob/01ffdc650fbbfcd3b34831599aa5a52599ac5d4b/research/collatz-gilbreath-shared-boundary-exact-suffix-and-extreme-transfers.md). The stronger dyadic and full ternary gates are still applied at the end.

For the 56-state prime veto, construct each Pell square table on the [quotient clock](https://github.com/eliottcassidy2000/math/blob/b12a33690a3e2d173e238770a419b9f9a4296e27/research/collatz-pell-square-true-period-and-shared-reader-quotient.md): if the two halves of the full state cycle give identical square sequences, use just the first half, with that half-period in every shared gcd. This is an exact projection, not dropping a phase by assuming a particular seam. Keep the same base labels and modulo-seven digit across all prime masks as before. For any remaining row, run the unmodified linked prime verifier from the 75 note.

| Reverse length at landing 4 | terminal rows reached by suffix-height search | exact dyadic passes | common small-prime mask survivors | full-phase visits | unresolved |
|---:|---:|---:|---:|---:|---:|
| 75 (regression) | 348436714 | 348416132 | 5155 | 14 | 0 |
| 76 | 477080627 | 477055379 | 10578 | 37 | 0 |
| 77 | 647540789 | 647510111 | 10210 | 16 | 0 |
| 78 | 2313155976 | 2313009278 | 23761 | 41 | 0 |

The 75 dyadic, mask and full-phase totals match the previous engine exactly. The 76 visits all finish with primes at most 6803; the 77 and 78 visits use at most 5119 and 8747 respectively. The new height count is of rows **reached after** the suffix prefilter, not the older unfiltered height/ternary total. For the bit-width checks, the largest slope product is bounded by $16\cdot3^{77}$ at length 78, the conditional constants used for the two exact named landings obey the earlier huge-seed bound, and the implementation aborts before using an out-of-range dyadic shift.

## Replay

Compile the C++ block as `scan.cpp` with `g++ -O3 -std=c++17 scan.cpp -o scan`. Use the unmodified Node block from the [75 note](https://github.com/eliottcassidy2000/math/blob/620c27929ee902fe355287ad7da7a5915aabfd71/research/collatz-third-square-join-early-landings-shared-56-state-bank.md) as `veto.cjs`:
```sh
./scan 75 75 > tapes-75.tsv
node veto.cjs tapes-75.tsv
./scan 76 76 > tapes-76.tsv
node veto.cjs tapes-76.tsv
./scan 77 77 > tapes-77.tsv
node veto.cjs tapes-77.tsv
./scan 78 78 > tapes-78.tsv
node veto.cjs tapes-78.tsv
```

```cpp
#include <bits/stdc++.h>
using namespace std;
using I=__int128_t;using U=__uint128_t;
I P2[125],P3[79];
string st(I x){if(!x)return "0";bool neg=x<0;if(neg)x=-x;string s;while(x){s+=char('0'+x%10);x/=10;}if(neg)s+='-';reverse(s.begin(),s.end());return s;}
I mod(I a,I m){I z=a%m;return z<0?z+m:z;}
I inv(I a,I m){I b=m,x=1,y=0;for(a=mod(a,m);b;){I q=a/b,c=a%b,z=x-q*y;a=b;b=c;x=y;y=z;}if(a!=1)abort();return mod(x,m);}
bool loc(I n,int N,I H){if(!n)return true;int v=0;for(;!(n&1);v++)n>>=1;return !(v&1)&&((U(n)*U(H))&(U(P2[min(3,N-v)])-1))==1;}
int L,j,r,g,t0,bits,d;I A,D,Bmark, m0,rhs[79][79],mm[79];bool cut[79][79],below[79][79];unsigned long long nheight,ndyad,nmask;
vector<bool> smask;I inv3[79];

struct Prime{int p;vector<pair<int,uint64_t>>x;vector<bool>S;};
vector<Prime> bank;
vector<vector<uint64_t>> tabgate[79];
void make_bank(){
 const long long E[]={4920977179LL,13043710528LL,5666050279LL,12298637428LL}, ES[]={23573,64920,89109,130456};
 for(int p=5;p<=1000;p+=2){
  bool isp=true;for(int t=2;t*t<=p;++t)if(p%t==0)isp=false;
  if(!isp)continue;
  vector<bool>S(p);for(int i=0;i<p;++i)S[i*i%p]=true;
  vector<int>x;int u=1,v=1;do{x.push_back(v*v%p);int uu=(5*u+12*v)%p;v=(2*u+5*v)%p;u=uu;}while(u!=1||v!=1);
  int d=x.size();
  if(d%2==0&&equal(x.begin(),x.begin()+d/2,x.begin()+d/2)){d/=2;x.resize(d);}
  int g1=gcd<long long>(d,14755320498LL),g2=gcd(d,131072);
  map<int,uint64_t> masks;for(int i=0;i<d;++i){
   uint64_t mask=0;int id=0;
   for(int a=0;a<4;a++)for(int b=0;b<4;b++)if(E[a]%2==ES[b]%2){
    if(E[a]%g1==i%g1&&ES[b]%g2==i%g2)
     for(int t=0;t<7;++t)if(t%gcd(d,7)==i%gcd(d,7))mask|=1ull<<(7*id+t);
    ++id;
   }
   if(mask)masks[x[i]]|=mask;
  }
  vector<pair<int,uint64_t>> keep(masks.begin(),masks.end());bank.push_back({p,move(keep),move(S)});
 }
 sort(bank.begin(),bank.end(),[](auto&a,auto&b){return make_pair(a.x.size(),a.p)<make_pair(b.x.size(),b.p);});
}
bool gate(int h,I ca,I co){
 uint64_t alive=(1ull<<56)-1;
 for(size_t k=0;k<bank.size();++k){
  auto& a=bank[k];int p=a.p;auto& arr=tabgate[h][k];
  if(arr.empty()){
   arr.assign(p,false);
   int F=int(mod(P3[h],p)*D*(14755320499LL%p)%p),u=int(mod(ca,p)*(8*mod(P3[20],p))*F%p);
   int v=int(mod(ca,p)*(92064214136LL%p)*F%p),w=int(D*(14755320499LL%p)*F%p);
   for(int t=0;t<p;++t)for(auto [x,mask]:a.x)if(a.S[(u*x+v+w*t)%p])arr[t]|=mask;
  }
  alive&=arr[int(mod(co,p))];if(!alive)return false;
 }
 return true;
}

unsigned long long remain;
static signed char best[79][65536];
unsigned norm3[79];
int floorH;
void build(){
 const unsigned M=65536, R=M-1, inv3=43691;
 vector<bool> sq(M);for(unsigned i=0;i<M;i++)sq[(uint64_t(i)*i)&R]=true;
 for(unsigned u=0;u<M;u++)best[0][u]=sq[(u-d)&R]?0:-100;
 for(int n=1;n<=L;++n)for(unsigned u=0;u<M;u++){
   unsigned v=(2*u)&R,w=((2*u-1)*inv3)&R;
   best[n][u]=max<int>(best[n-1][v],1+best[n-1][w]);
 }
 floorH=0;while(A*P2[L]>=D*P3[floorH])++floorH;
 for(int h=0;h<=L;++h)norm3[h]=unsigned(inv(P3[h],65536));
}
void dfs(int l,int h,I c,U word){
 if(cut[l][h])return;
 if(h+best[L-l][(unsigned(c)*norm3[h])&65535]<floorH)return;
 if(l==L){
  if(!below[l][h])return;
  nheight++;
  I H=P3[h],co=c-d*H,ca=A*(P2[l]+H);
  unsigned ix=unsigned(U(co)*U(inv3[h]))&(smask.size()-1);
  if(!smask[ix])return;
  nmask++;
  int v=0;for(I u=co;!(u&1);u/=2)++v;
  for(int k=7;k<=max(7,(v+j+5)/3);++k){
   int t=3*k-j,N=t+3;if(N>=125)abort();U mask=U(P2[N])-1; I z=I((U(ca)*U(P2[t])+U(co))&mask);
   if(loc(z,N,H)){
    ndyad++;if(!gate(h,ca,co))return;remain++;cout<<j<<" "<<l<<" "<<h<<" "<<st(c)<<" "<<st(ca)<<" "<<st(co)<<" "<<st(I(word))<<"\n";break;
   }
  }
  return;
 }
 dfs(l+1,h,2*c,word<<1);
 I c1=2*c-P3[h];
 if(h>=g+22||mod(c1,mm[h+1])==rhs[l+1][h+1])dfs(l+1,h+1,c1,(word<<1)+1);
}
int main(int argc,char**argv){
 P2[0]=P3[0]=1;for(int i=1;i<125;i++)P2[i]=2*P2[i-1];for(int i=1;i<79;i++)P3[i]=3*P3[i-1];
 make_bank();
 for(L=atoi(argv[1]);L<=atoi(argv[2]);++L)for(r=1;r<=1;++r){
  j=3+r;g=2+r;D=P2[j];A=P3[g];d=r==1?7:10;t0=21-j;bits=t0+3;
  int M=1<<bits, delta=int((A*P2[t0])%M);vector<bool>S(M);smask.assign(M,false);
  for(unsigned x=0;x<unsigned(M);++x)S[(U(x)*x)&(M-1)]=true;
  for(int x=0;x<M;++x)smask[x]=S[x]||S[(x+delta)&(M-1)];
  for(int h=0;h<=L;++h){mm[h]=P3[min(h,g+22)];inv3[h]=inv(P3[h],M);}
  I P=14755320499LL,J=P3[20],K=92064214136LL,dt=P3[g+22];Bmark=mod((32*J+K)*inv(P,dt),dt);
  for(int l=1;l<=L;l++)for(int h=0;h<l;h++){
   rhs[l][h]=mod(-mod(A*P2[l],dt)*mod(Bmark*inv(D,dt),dt),mm[h]);
   cut[l][h]=(A*P2[L]>D*P3[h+L-l]);
   below[l][h]=(A*P2[l]<D*P3[h]);
  }
  nheight=ndyad=nmask=remain=0;for(auto& x:tabgate){x.clear();x.resize(bank.size());}
  build();dfs(1,0,-2*d,0);
  cerr<<"L="<<L<<" j="<<j<<" height="<<nheight<<" suffix="<<nmask<<" dyad="<<ndyad<<" reduced="<<remain<<"\n";
 }
}

```
