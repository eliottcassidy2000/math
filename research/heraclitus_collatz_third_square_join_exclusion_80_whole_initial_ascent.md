# Third fresh Collatz raw-square join excluded through 80 inverses on the fixed initial ascent

For the genuine (32,32) pair and each rung k≥7, **there is no third fresh raw-square join from below the marked source on the initial repeated-110 ascent through inverse length 80**. The positive pair itself is not affected. This adds the missing landing 4 at length 80 to the [length-79 whole-ascent certificate](https://github.com/eliottcassidy2000/math/blob/f689ea44fb5edf177f70039449396fcc5c529021/research/heraclitus_collatz_third_square_join_exclusion_79_whole_initial_ascent.md). [Landing 5](https://github.com/eliottcassidy2000/math/blob/c555a67a59a2ec3f92e32823201b5240490b5cb8/research/collatz-landing-five-excluded-through-86.md) and [later available landings](https://github.com/eliottcassidy2000/math/blob/785cae276a445de7bd798f9751038a98e9ed9a19/research/collatz-third-join-exclusion-76-away-from-landing-four.md) already reach 86. There is no seam or finite seed cap. Nothing here excludes a longer arm, a different ascent, or a third seed outside the named model.

| Stage, length 80 / landing 4 | Count |
|---|---:|
| Exclusive ternary prefixes of length 16 | 138 |
| Terminal height and suffix-mask candidates | 11,011,457,923 |
| Exact 2-adic passes | 11,011,453,439 |
| Shared small-prime phase-bank survivors | 122,864 |
| Needing full linked replay | 188 |
| Unresolved | 0 |

By odd-inverse count 51 through 60 the emitted numbers are 72,633 / 15,781 / 24,162 / 9,110 / 621 / 411 / 116 / 27 / 2 / 1. The aggregate replay's largest full-gate prime is 9601 among reported vetoes. TSV SHA-256: `fa0cae8c1440a84d9eb5aa113241bd2e7a4c834916f47cefc14fab6110d3deff`.

## Exact pruning and integer range

The reverse state is (l,h,c), with affine numerator 2^l y+c and denominator 3^h (with the marked translation already built into c). Under normalization u=c/3^h in Z/(2^20), an even reverse takes u to 2u, an odd reverse to (2u−1)/3. The best-suffix table maximizes the number of odds in such unfiltered suffixes that land in the original marked low-bit union of square masks; impossible states remain negative. Ignoring intermediate ternary constraints here only enlarges the suffix possibilities, so pruning when h+best is below the necessary height floor is safe; the actual scanner still applies every original ternary test and the full terminal gates. The inverse of 3 modulo 2^20 is 699051. The scan begins at the mandatory even predecessor and splits the following ternary search into disjoint length-16 prefixes, without filtering on a sharding heuristic.

The first eight stages have respectively 1, 2, 3, 5, 6, 9, 11 compatible prefixes at stages 2 through 8, with respective maxima 0,1,2,3,3,4,4 odds. Thus h≤76 at any length-80 leaf. The tabulated slope comparisons are integer divisions rather than 128-bit products. The raw ca fits since 27(2^80+3^76)<2^127. For fixed h the largest magnitude of the signed odd contribution to c is attained when the odds are placed earliest; the upper envelope increases with h. Thus 14·2^79+8(3^76−2^76)+7·3^76 bounds the magnitude of the marked co and is below 2^127. Low-bit unsigned operations intentionally reduce modulo the target power of 2. The second verifier uses BigInt throughout.

## Reproduction

Save the Python and C++ blocks below as `prefix80.py` and `shard.cpp`. For `veto.cjs`, use the complete unmodified Node block in the [pinned length-75 linked verifier](https://github.com/eliottcassidy2000/math/blob/620c27929ee902fe355287ad7da7a5915aabfd71/research/collatz-third-square-join-early-landings-shared-56-state-bank.md), keeping its final no-open assertion. These shards can be dispatched in parallel, concatenating in the original prefix order. The straightforward serial batch below may take substantial CPU time.

```sh
g++ -O3 -std=c++17 shard.cpp -o shard
python prefix80.py > words
mkdir -p shards
while read -r w; do ./shard 80 80 "$w" > "shards/$w.tsv" 2> "shards/$w.log" || exit; done < words
while read -r w; do cat "shards/$w.tsv"; done < words > sharded-80.tsv
wc -l sharded-80.tsv
sha256sum sharded-80.tsv
node veto.cjs sharded-80.tsv > sharded-veto80.json
sha256sum sharded-veto80.json
```

Verifier JSON SHA-256: `8214bd0d08f8314622eea1b907e2460e607f8124fc60ebd5abc5825050bb9cb1`.

```python
A,D,d,g=27,16,7,3
dt=3**(g+22)
B=((32*3**20+92064214136)*pow(14755320499,-1,dt))%dt
states=[("0",0,-2*d)]
for l in range(2,17):
 nxt=[]
 for w,h,c in states:
  nxt.append((w+'0',h,2*c))
  hh=h+1
  k=3**min(hh,g+22)
  if hh>g+22 or (2*c-3**h+A*2**l*B*pow(D,-1,dt))%k==0:
   nxt.append((w+'1',hh,2*c-3**h))
 states=nxt
 if l<=8:
  print(l,len(states),max(h for _,h,_ in states),file=__import__('sys').stderr)
assert len(states)==138
print("\n".join(w for w,_,_ in states))
```

```cpp
#include <bits/stdc++.h>
using namespace std;
using I=__int128_t;using U=__uint128_t;
I P2[125],P3[81];
string st(I x){if(!x)return "0";bool neg=x<0;if(neg)x=-x;string s;while(x){s+=char('0'+x%10);x/=10;}if(neg)s+='-';reverse(s.begin(),s.end());return s;}
I mod(I a,I m){I z=a%m;return z<0?z+m:z;}
I inv(I a,I m){I b=m,x=1,y=0;for(a=mod(a,m);b;){I q=a/b,c=a%b,z=x-q*y;a=b;b=c;x=y;y=z;}if(a!=1)abort();return mod(x,m);}
bool loc(I n,int N,I H){if(!n)return true;int v=0;for(;!(n&1);v++)n>>=1;return !(v&1)&&((U(n)*U(H))&(U(P2[min(3,N-v)])-1))==1;}
string chosen; int L,j,r,g,t0,bits,d;I A,D,Bmark, m0,rhs[81][81],mm[81];bool cut[81][81],below[81][81];unsigned long long nheight,ndyad,nmask;
vector<bool> smask;I inv3[81];

struct Prime{int p;vector<pair<int,uint64_t>>x;vector<bool>S;};
vector<Prime> bank;
vector<vector<uint64_t>> tabgate[81];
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
static signed char best[81][1048576];
unsigned norm3[81];
int floorH;
void build(){
 const unsigned M=1048576, R=M-1, inv3=699051;
 for(unsigned u=0;u<M;u++)best[0][u]=smask[(u-d)&R]?0:-100;
 for(int n=1;n<=L;++n)for(unsigned u=0;u<M;u++){
   unsigned v=(2*u)&R,w=((2*u-1)*inv3)&R;
   best[n][u]=max<int>(best[n-1][v],1+best[n-1][w]);
 }
 floorH=0;while((A*P2[L])/D>=P3[floorH])++floorH;
 for(int h=0;h<=L;++h)norm3[h]=unsigned(inv(P3[h],1048576));
}
void dfs(int l,int h,I c,U word){
 if(cut[l][h])return;
 if(h+best[L-l][(unsigned(c)*norm3[h])&1048575]<floorH)return;
 if(l==L){
  if(!below[l][h])return;
  nheight++;
  if(h>=77) abort();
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
 if(l>=int(chosen.size()) || chosen[l]=='0')dfs(l+1,h,2*c,word<<1);
 I c1=2*c-P3[h];
 if((l>=int(chosen.size()) || chosen[l]=='1') && (h>=g+22||mod(c1,mm[h+1])==rhs[l+1][h+1]))dfs(l+1,h+1,c1,(word<<1)+1);
}
int main(int argc,char**argv){
 if(argc>3)chosen=argv[3];
 P2[0]=P3[0]=1;for(int i=1;i<125;i++)P2[i]=2*P2[i-1];for(int i=1;i<81;i++)P3[i]=3*P3[i-1];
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
   cut[l][h]=((A*P2[L]-1)/D>=P3[h+L-l]);
   below[l][h]=((A*P2[l])/D<P3[h]);
  }
  nheight=ndyad=nmask=remain=0;for(auto& x:tabgate){x.clear();x.resize(bank.size());}
  build();dfs(1,0,-2*d,0);
  cerr<<"L="<<L<<" j="<<j<<" height="<<nheight<<" suffix="<<nmask<<" dyad="<<ndyad<<" reduced="<<remain<<"\n";
 }
}
```
