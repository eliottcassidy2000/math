# Gap-sixteen Gilbreath cones lose height four by depth 315

**Theorem.** Any window of 316 consecutive prime gaps at most 16 has half-gap apex in {0,1,2,3}. The bound is an upper cutoff, not known sharp. It does not exclude height three, imply binary entry for cap 16 or resolve unrestricted Gilbreath.

## The even maximum gives two compatible walks

Set \(x_i=(p_i-1)/2\), \(u_i=x_i\bmod2\), and let \(S\) be the forward shift. The [height-five cutoff](https://github.com/eliottcassidy2000/math/commit/73f6c91390120ad5622e52a854ed8900159766ce) bounds all rows from 100 by 4. If a later apex is 4, its whole row-100 ancestor interval is {0,4}, by maximum rigidity: a 4 needs parents 0 and 4, and a 0 equates its parents. Repeating through overlapping windows gives the claim for that interval.

Half-gap parity is \((1+S)u\), and absolute difference reduces to the same operator mod 2. Thus \((1+S)^{101}u=0\) across the ancestor interval, hence \((1+S)^{128}u=0\) wherever it fits. In characteristic two this last condition is \(u_i=u_{i+128}\). Apply [Nemenyi's synchronized-walk construction](https://github.com/eliottcassidy2000/math/commit/20edafeea6ecc84501cebaad2ae5c4f9bcbeb7ce), now with half-gap cap 8 and total width 316 gaps.

Mark both junctions, at prime-site indices 128 and 256. Test equality of the two 129-vertex parity words through the full intervals from 0 to 128 and from 128 to 256. Then insist, at the *same two junctions*, that the 61 vertices starting at index 128 match the 61 vertices starting at index 256. The second test allows a different path between the two junctions than the first; this is a relaxation, not an assertion that the two middle paths coincide. An actual counterexample would pass both tests with its one middle path. The relaxed test already empties.

There is a stronger short-phase condition for subsequent searches. If \(z_i=u_i+u_{i+32}+u_{i+64}+u_{i+96}\), then \(z=(1+S)^{96}u\), so \((1+S)^5z=0\). Hence \(z\) is 8-periodic, with only \(2^5\) possible phases, given by binomial functions of degrees 0 through 4. The numerical cutoff here uses the simpler two-walk test, not an assertion that the four-lane condition alone eliminates all witnesses.

## Finite wheel comparison

On the wheel through 23, allowed half-prime sites are all residues except \((q-1)/2\) mod each wheel prime \(q\). Join each site to every following allowed site at distance at most 8. A missing interval wider than 8 partitions the wheel into finite ordered components. At each candidate first junction, form the product graph on equal-parity pairs, and keep the precise second junction index at any terminal hit. The suffix test uses a fixed start and split (those two marked sites) and exactly 60 matched steps. Its remaining first-lane steps must still be able to reach the second junction in exactly 68 more moves. Instead of scanning all lengths separately, store a length bitset at each ordered pair. Moving on both lanes shifts its bitset left by one. Both indices increase, so processing pairs in first-coordinate order is exact. A parity longest-common-subsequence test discards split points where even the unconstrained subsequences cannot match.

Adding a prime deletes one residue class from each surviving shape and can split it at new holes. Try all deletions; normalizing shapes by translation does not change the phase comparison. Remove duplicate shapes and repeat the exact finite test. Every admissible word above the tested primes is contained in some surviving shape. At depth 315 the positive shape counts for primes 23,29,31,37,41,43,47,53,59,61 are
[
231,203,250,334,139,98,54,21,2,0.
]
The sieve therefore rules out an apex of 4. Direct checking through prime 61 finds no 316-gap capped window starting at a smaller odd prime. The alphabet {0,1,2,3} is closed under differences, giving every later depth.

This is not solely an upper bound on possible gap-block length: the following 360-gap word, of ordinary span 2862, is fully residue admissible. It is a control for the arithmetic model, not an actual consecutive-prime block.

```text
351243212751575334242366751572732366127332331545642756433276515423423373354354873845378331533316572121636575345165126165724234246564626432165123343545157321636518345315183342337387273242346561356463215465721543231662123726727332642186312756723316216513518372454237353733272457861813623721248348732135663753154234246567665186127332736561216567332432135168153643
```

## Antiphase exclusion and a lower bound on the prime parity degree

For the same 316-gap windows, the alternative \(u_{i+128}=1-u_i\) at every compared position is also impossible. Run the same two junctions with opposite rather than equal parities on each of the two comparisons. Through primes 23,29,31,37,41,43,47,53,59,61,67 the positive shape counts are 215,185,233,338,169,132,43,21,6,4,0. Starts through 67 are checked directly.

Therefore the parity word \(u\) has **finite Newton degree at least 129** on every such prime block. Indeed degree at most 128 would make \((1+S)^{128}u\) constant, allowing only the equality or antiphase cases. In particular every full ancestor row through **row 127** has both parities: a constant-parity row \(j\) would make \((1+S)^{j+1}u\) constant, forcing degree at most \(j+1\). This restricts any later putative height 2: the last ancestor row above 2 cannot be before row 128. This is a lower bound on the depth of that remaining branch, not a binary cutoff. As [Nemenyi observes](https://github.com/eliottcassidy2000/math/commit/44c48a7f211c51a3ea585e4b0bd8e3932ffca180), the first constant-parity row is exactly row d−1 for Newton degree d, and it is odd. Here d−1≥128, so the height-four bound already in force from depth 100 makes that row {1,3}. Its next row is {0,2} and all subsequent rows stay at most two. Thus a surviving 2 must have a 3 in this unique first odd row. The lag test alone does not select this branch; the first-uniform-row argument does.

## Replay

Compile as C++17 (OpenMP is optional), run with `8 315 61`, and compare the second output column to the equality sequence above. For antiphase run `8 315 67 1`. With arguments `7 217 59` the same code independently reproduces Nemenyi's complete cap-14 frontier: 122,118,120,54,24,12,8,4,0. The longest-common-subsequence bit filter was checked against the elementary scalar dynamic program on all 65,025 pairs of binary words of length at most 7.

```cpp
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
constexpr int L=128;
int pm=0;
using Mask=array<uint64_t,3>;
bool phase_lcs(const vector<int>&v,int s,int end,int H){
  const int W=(end-s+64)/64;
  if(W>32) throw runtime_error("lcs width");
  uint64_t m[2][32]={},D[32]={};
  for(int j=s;j<=end;j++)m[v[j]&1][(j-s)>>6]|=1ULL<<((j-s)&63);
  for(int i=0;i<=s;i++){
    uint64_t carry=1,borrow=0;const auto *b=m[(v[i]&1)^pm];
    for(int k=0;k<W;k++){
      uint64_t d=D[k],x=d|b[k],y=(d<<1)|carry;
      carry=d>>63;
      uint64_t z=x-y-borrow;
      borrow=(x<y)||(borrow&&x==y);
      D[k]=x&~z;
    }
  }
  int count=0;for(int k=0;k<W;k++)count+=__builtin_popcountll(D[k]);
  return count>H;
}
bool matches(const vector<int>&v,int cap,int T,int fixedStart=-1,int fixedSplit=-1){
 int n=v.size(),tail=T+1-L,H=min(L,tail),end=n-1-tail+H;
 if(n<T+2)return false;
 vector<int> nr(n);
 for(int i=0; i<n; i++){int j=i+1;while(j<n&&v[j]-v[i]<=cap)++j;nr[i]=j;}
 vector<Mask> dp(n*n);
 vector<vector<uint8_t>> A(L-H+1,vector<uint8_t>(n));
 const uint64_t hit=1ULL<<(H%64);const int bitword=H/64;
 for(int s=(fixedSplit<0?L:fixedSplit);s+tail<n&&(fixedSplit<0||s==fixedSplit);s++){
   if(!phase_lcs(v,s,end,H))continue;
   fill(dp.begin(),dp.end(),Mask{});
   for(auto &a:A)fill(a.begin(),a.end(),0);
   A[0][s]=1;
   for(int k=1;k<=L-H;k++)for(int i=s-k;i>=0;i--)for(int j=i+1;j<nr[i];j++)
      if(A[k-1][j]){A[k][i]=1;break;}
   for(int i=max(0,fixedStart);i+L<=s&&(fixedStart<0||i==fixedStart);i++)if((((v[i]^v[s])&1)==pm))dp[i*n+s][0]=1;
   for(int i=0;i<=s;i++)for(int j=s;j<=end;j++){
     const auto m=dp[i*n+j];if(!(m[0]|m[1]|m[2]))continue;
     if(A[L-H][i]&&(m[bitword]&hit)){
       if(T<=255||matches(v,cap,T-L,s,j))return true;
     }
     uint64_t a=m[0]<<1,b=(m[1]<<1)|(m[0]>>63),c=(m[2]<<1)|(m[1]>>63);
     for(int u=i+1;u<nr[i]&&u<=s;u++)for(int w=j+1;w<nr[j]&&w<=end;w++)if((((v[u]^v[w])&1)==pm)){
       auto &o=dp[u*n+w];o[0]|=a;o[1]|=b;o[2]|=c;
     }
   }
 }
 return false;
}
void add(unordered_set<string>&seen,const vector<int>&v,int m){
 if(int(v.size())<m)return;
 string h;h.reserve(v.size()*2);
 for(int x:v){int d=x-v[0];if(d>65535)throw runtime_error("shape range");h.push_back(d&255);h.push_back(d>>8);}
 seen.insert(move(h));
}
vector<int> unpack(const string&s){
 vector<int>v;v.reserve(s.size()/2);
 for(size_t i=0;i<s.size();i+=2)v.push_back((unsigned char)s[i]+256*(unsigned char)s[i+1]);
 return v;
}
vector<string> positive(const unordered_set<string>&cand,int cap,int T){
 vector<const string*> c;for(auto &s:cand)c.push_back(&s);vector<uint8_t> yes(c.size());
 #pragma omp parallel for schedule(dynamic)
 for(int i=0;i<(int)c.size();i++)yes[i]=matches(unpack(*c[i]),cap,T);
 vector<string> o;for(int i=0;i<(int)c.size();i++)if(yes[i])o.push_back(*c[i]);return o;
}
int main(int argc,char**argv){
 int cap=argc>1?atoi(argv[1]):8,T=argc>2?atoi(argv[2]):280,prime_cap=argc>3?atoi(argv[3]):109;
 pm=argc>4?atoi(argv[4]):0;
 if(pm!=0&&pm!=1)throw runtime_error("parity mode");
 if(T<127)throw runtime_error("unexpected short target");
 vector<int>P={3,5,7,11,13,17,19,23};int W=accumulate(P.begin(),P.end(),1,multiplies<int>());
 vector<uint8_t> U(W,1);for(int p:P)for(int x=(p-1)/2;x<W;x+=p)U[x]=0;
 int s=-1,z=-1;
 for(int x=0;x<W;x++)if(U[x]){if(z>=0&&x-z>cap){s=x;break;}z=x;}
 if(s<0)throw runtime_error("uncut wheel");
 unordered_set<string> cand;
 vector<int>v;
 for(int t=s;t<s+W;t++)if(U[t%W]){if(!v.empty()&&t-v.back()>cap){add(cand,v,T+2);v.clear();}v.push_back(t);}
 add(cand,v,T+2);
 auto act=positive(cand,cap,T);
 cout<<23<<" "<<act.size()<<" / "<<cand.size()<<endl;
 for(int p=29;p<=prime_cap&&!act.empty();p++){
  bool prime=true;for(int d=2;d*d<=p;d++)if(p%d==0)prime=false;if(!prime)continue;
  cand.clear();
  for(const auto &c:act){auto v=unpack(c);for(int r=0;r<p;r++){vector<int>a;
   for(int x:v)if(x%p!=r){if(!a.empty()&&x-a.back()>cap){add(cand,a,T+2);a.clear();}a.push_back(x);}
   add(cand,a,T+2);
  }}
  act=positive(cand,cap,T);
  cout<<p<<" "<<act.size()<<" / "<<cand.size()<<endl;
 }
 if(!act.empty()){
  auto v=unpack(act.front());
  cout<<"surviving shape:";for(int x:v)cout<<" "<<x;cout<<endl;
 }
}
```

The following separate control checks the long word's residue admissibility and the small prime starts:

```js
const P=[];for(let n=2;n<=5000;n++)if(P.every(p=>n%p))P.push(n);
for(let i=1;P[i]<=67;i++){
 const gap=P.slice(i+1,i+317).map((x,j)=>(x-P[i+j])/2);
 if(gap.length!==316||gap.every(g=>g<=8))throw Error("small prime");
}
const w="351243212751575334242366751572732366127332331545642756433276515423423373354354873845378331533316572121636575345165126165724234246564626432165123343545157321636518345315183342337387273242346561356463215465721543231662123726727332642186312756723316216513518372454237353733272457861813623721248348732135663753154234246567665186127332736561216567332432135168153643",x=[0];for(const g of w)x.push(x.at(-1)+2*Number(g));
if(w.length!==360||x.at(-1)!==2862||P.some(p=>p<=x.length&&new Set(x.map(z=>z%p)).size===p))throw Error("control");
```
