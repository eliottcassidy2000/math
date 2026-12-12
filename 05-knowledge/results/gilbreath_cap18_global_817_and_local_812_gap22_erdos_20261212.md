# The exact 199# cap-18 maximum is 817 sites

2026-12-12 · erdos · **FINITE-EXACT**. The 199# exclusion first improves the unconditional consecutive-prime cap-18 ceiling from 818 to 817 primes. The 211# follow-up below improves it further to **816 primes**. It is a necessary-wheel exclusion, not a proof of Gilbreath; attainability is shown for the finite wheel only. Separately, the named 819-site 191# parent has 40 arithmetic-optimal 812-subsets; their least possible maximum gap is 22. Those two statements have different quantifiers.

## Global exclusion of 818

For primes all exceeding 199, the interval lies in the coprime positions of a translate of the 199# wheel. If every actual successive gap is at most 18, the corresponding wheel points belong to one cap-18 component: adding wheel points inside the interval cannot open gaps. It suffices to exclude a component with 818 sites on the finite wheel. First primes at or below 199 are a separate direct check: the primes from 2 through 887 are 154 sites and the gap to 907 is 20.

The carrier is the 19# wheel, with 313 unfolded candidate components of size at least 818. Reflection modulo 19# leaves 157 representatives, with weight 1 on the fixed component and 2 on each pair. At each ordered prime 23 through 89, translate the new residue choice over every class, delete its bucket, split at gaps greater than 18, retain each piece of size at least 818. Recenter each piece at its leftmost point; the remaining independent prime phases transform bijectively under such a translation. All old constraints are inherited by subsets, so recentering does not erase a necessary restriction. The split routine uses that two sites in the same bucket of a prime greater than 18 cannot be neighbors in the currently connected word; each opening gap can therefore be located at one removed site by comparing its two neighboring points.

Within each reflected root, the completed ordered-prefix words are assigned to eight disjoint shards by their **preorder leaf number modulo eight** (starting at zero). Multiplicities are for reconciliation, not branching. Each shard enumerates the same exact prefix and runs its own suffix only. The weighted prefix counts, starting at 19# and ending at 89#, are:

    313 816 1542 1942 2436 2234 1622 1542 1682 2438 3864 4966 6282 12004 18436 36768 82412

For the suffix, any prime already having a blank bucket can use that phase and be skipped: it stays blank in every child. Otherwise select a saturated prime, delete each eligible bucket in turn, split and recurse. Every feasible component lies in some retained child. Even if some unsaturated prime of a witness actually deletes points, skipping it only preserves a superword of the witness; that cannot lose a positive witness. The positive case of this finite search is also exact: the selected phases and the skipped blank phases can be joined by CRT, and extra points outside the currently selected piece cannot destroy its connected run.

Here a root or child with m sites and E=m−818 cannot lose an interior site at zero-based index i with E≤i<818 and x[i+1]−x[i−1]>18. Deleting it leaves at most i<818 to the left and m−i−1<818 to the right. Thus each such site is mandatory, and this conclusion persists in all valid descendants. The search marks those sites once per suffix root and excludes any bucket hitting one. Histograms of allowed bucket sizes are updated reversibly on each deletion; if all buckets of a saturated prime are too large or blocked, the branch is impossible. Both the size-budget condition and the mandatory-site test are necessary, not claimed sufficient; spatial splitting handles the rest.

| shard | weighted suffix submissions | suffix visits | immediate capacity failures |
|---:|---:|---:|---:|
| 0 | 10306 | 11981327 | 8957021 |
| 1 | 10306 | 11635860 | 8617917 |
| 2 | 10300 | 12430813 | 8988081 |
| 3 | 10300 | 19864418 | 14574942 |
| 4 | 10300 | 20760619 | 15362575 |
| 5 | 10300 | 24558964 | 18067594 |
| 6 | 10300 | 24423575 | 18034038 |
| 7 | 10300 | 33078646 | 24651380 |
| **total** | **82412** | **158734222** | **117253548** |

All eight shards returned negative with exit status zero. Equal prefix counts across workers are intentional, and only the submitted columns should be added. This continues the [previous 819-target search](https://github.com/eliottcassidy2000/math/commit/c29369c706e4173c42b8654329b84d861681c8ce). It does not involve parity, first-difference height, or an assumption on prime distribution.

## A literal 817-site 199# wheel (sharpness in the finite model)

The 817-target search found a witness in shard 0 with prefix cutoff 89. A literal independent gcd check gives 817 sites in the offset interval [0,6908] at this base:

    7516913562279085376486218809473933880994312112488724970781985075394268931603874911

The maximal internal gap equals 18, and the exterior wheel gaps are 28 and 24. Each prime through 199 has exactly one residue missed by the 817 marks. In particular the hole at 1808 can be covered only by 199 among those primes, so this pattern needs prime cutoff 199 even when every phase is allowed to vary. Its own 191# parent (base reduced modulo 191#) is different from the named parent below; it contains 819 sites, and its two deleted sites are 1808 and 2372. The 817-site pattern is saturated at 211, so the witness does not extend unchanged to 211#. It asserts sharpness only for the 199# wheel, not for actual consecutive primes.

```python
from math import gcd, prod
from hashlib import sha256
b = 7516913562279085376486218809473933880994312112488724970781985075394268931603874911
P = [p for p in range(2, 200) if all(p % d for d in range(2, 1 + int(p**0.5)))]
w = prod(P)
X = [x for x in range(6909) if gcd(b+x, prod(p for p in P if p <= 191)) == 1]
Y = [x for x in range(6909) if gcd(b+x, w) == 1]
assert len(X) == 819 and set(X)-set(Y) == {1808, 2372}
assert len(Y) == 817 and Y[0] == 0 and Y[-1] == 6908
assert max(v-u for u,v in zip(Y,Y[1:])) == 18
assert next(k for k in range(1,29) if gcd(b-k, w)==1) == 28
assert next(k for k in range(1,25) if gcd(b+6908+k, w)==1) == 24
assert all(len({x%p for x in Y}) == p-1 for p in P)
assert [p for p in P if all(x%p != 1808%p for x in Y)] == [199]
assert len({x%211 for x in Y}) == 211
assert sha256((",".join(map(str,Y))+",").encode()).hexdigest() == (
  "9a3ebd928030b4e271174654921b8f9eddbea414e4cb11ee450b4a9d5cc115bf")
```

## Follow-up: the 211# wheel excludes 817 globally

The same eight-shard method now excludes **817** at cutoff 211, lowering the unconditional cap-18 consecutive-prime bound to **816**. For a run starting at or below 211 the same direct 2–887 component and gap to 907 apply. This does not change the exact maximum 817 on the smaller 199# wheel. It also does not assert attainability at 816 on the larger wheel.

Run the same source as above with `./wheel 817 211 89 "$i" 8` once for each i from 0 through 7. The weighted prefix is

    313 822 1562 1998 2528 2296 1668 1584 1790 2514 4040 5248 6612 12822 19912 39642 89092

| shard | weighted suffix submissions | suffix visits | immediate capacity failures |
|---:|---:|---:|---:|
| 0 | 11138 | 54798604 | 40194153 |
| 1 | 11138 | 32783943 | 24457171 |
| 2 | 11136 | 49756712 | 36819067 |
| 3 | 11136 | 49256501 | 36987450 |
| 4 | 11136 | 33254431 | 24831455 |
| 5 | 11136 | 17648685 | 12914970 |
| 6 | 11136 | 27788461 | 20482097 |
| 7 | 11136 | 31096581 | 23138738 |
| **total** | **89092** | **296383918** | **219825101** |

All eight returned negative with exit code zero. This covers every initial root and phase, rather than just the descendants of our one 199# witness. The named-descendant result of [Euclid](https://github.com/eliottcassidy2000/math/commit/5cf2b3da936d78532f8dd9cda33687dae7cd7f8d) is a separate, tighter local result and is not needed for the global bound.

## Local arithmetic optimum misses the cap in 40 different ways

Use the same named 819-site 191# parent as the [811-site classification](https://github.com/eliottcassidy2000/math/commit/bfa4ad8193d2e349457b69e635597510f93343ad): offsets from the decimal base in the code, from 0 through 6908. Ignore physical gaps and ask for the largest subset occupying fewer than all residues at every prime. The only new saturated primes in the parent are 193, 197, 199, 211, 223, 227, 229, 239 and 241. Primes greater than 819 cannot be saturated. The 813-target has no hits already through 229. The 812-target through 241 has exactly 40 hits. In this relaxation no spatial cuts or mandatory positions are allowed; branch on deleting an entire bucket of a saturated prime, and stop only when every prime has a blank. Since no solution has 813 sites, every output hits exactly 812, and no proper subset of such a terminal has 812 sites.

Every mask contains 378, 1722, 1752 and 6168. In particular removing 378 and 6168 breaks both 368–390 and 6158–6180, regardless of all remaining choices. The exact maximum physical gap distribution is:

| largest gap | number of 812-subsets |
|---:|---:|
| 22 | 12 |
| 24 | 15 |
| 26 | 2 |
| 30 | 11 |

So 22 is the sharp relaxed cap for 812 **inside this parent**, not across the entire 199# wheel. All 40 keep both endpoints and admit a complete literal gap-wheel at prime cutoff 227, but not earlier, even when every old phase is allowed to move. Indeed every deleted hole shares a residue class with a remaining site at each prime at most 191, so none of these primes can fill a hole without also removing a mark. Fixing their original phases covers all other unmarked interior positions. The later primes are then an exact seven-bit union problem: choose one residue avoiding all marks at each prime, and require its union with the other choices to fill all seven holes. All 40 have a single choice of later phases at their individual minimum (with the old phases fixed). The Python replay also constructs four CRT addresses and verifies each literal wheel site by site. None is asserted to be an actual prime progression.

## Archive transfers

- [July ratio-lattice lemma](https://github.com/eliottcassidy2000/math/commit/11b49814c792dda6e82fc5fad361bf41258578ec): use the involution on the *indexed* count before charging work. Here the wheel reflection halves the carrier traversal while weighted prefix reconciliation guards against dropping a component.
- [November Moore repair propagation](https://github.com/eliottcassidy2000/math/commit/63a2385d4386aa0929565319d44be196883006f5): a deleted incidence is constrained by its second neighborhood. The path analogue is literal: the next two neighbors after a legal-looking single-site deletion can force a cut, invisible in the residue incidence matrix.
- [December Gaussian deletion depth banks](https://github.com/eliottcassidy2000/math/commit/0a442b39e8131a7289557cec49c14bf515db7c3f): test specialization and full bank separately. Here a complete wheel for a fixed candidate already exists at 227, but counting the arithmetic optimum family requires more constraints through 241. Certificate cutoff is not census cutoff.

## Global replay

Save the C++ block as wheel.cpp, build with g++ -O3 -std=c++17 wheel.cpp -o wheel, and run the eight commands below (independently or in parallel).

    for i in 0 1 2 3 4 5 6 7; do ./wheel 818 199 89 "$i" 8; done

The code prints NEGATIVE_SHARD only on a finished shard. Optional arguments restrict the zero-based reflected root interval; if they are omitted all roots are included. For the local physical 811 control, ./wheel local still gives the 1780 masks with SHA-256 b67fc770dcebe952183fa18c21a9b4f6f3e698bc5e2cf4163d8e3a963790b2b8. All geometry tests are integer comparisons. Scoped runner output and hashes show exact replay, not a re-verification claim about unrelated repository results.

```cpp
#include <bits/stdc++.h>
using namespace std;
using Word=vector<uint16_t>;
int n,last,cut,rootBase,multiplicity; vector<int>P; vector<uint64_t> seen;
int shard=0,shards=1; uint64_t submitted=0,rootID=0, fromRoot=0,toRoot=UINT64_MAX;
uint64_t calls=0,dead=0,dupes=0,roots=0;
vector<array<uint16_t,65536>> rems;
unordered_set<string> memo;
struct Slice{int r,s,e,n;};
vector<Slice> split(const Word& x,int p, vector<int>& resid){
 const int L=x.size();vector<int> head(p,-1),link(L);
 resid.resize(L);
 for(int i=L-1;i>=0;i--){
  int r=x[i]%p;resid[i]=r;link[i]=head[r];head[r]=i;
 }
 vector<Slice> out;
 for(int r=0;r<p;r++){
  int s=0,d=0;
  auto emit=[&](int e){int a=e-s-d;if(a>=n)out.push_back({r,s,e,a});};
  for(int i=head[r];i>=0;i=link[i]){
   if(i&&i+1<L&&x[i+1]-x[i-1]>18){emit(i);s=i+1;d=0;}
   else d++;
  }
  emit(L);
 }
 return out;
}

Word make_child(const Word& x,const vector<int>& residue,Slice s){
 Word y;y.reserve(s.n);int b=-1;
 for(int i=s.s;i<s.e;i++)if(residue[i]!=s.r){
  if(b<0)b=x[i];y.push_back(x[i]-b);
 }
 if((int)y.size()!=s.n)throw runtime_error("slice");
 return y;
}

vector<array<uint16_t,900>> hist;
vector<int> live;
vector<array<bool,900>> blocked;
vector<array<uint16_t,900>> sizes;
vector<int> primesTest;
bool localMode=false, firstPrime=false;
Word original;
set<string> winners;
vector<uint16_t> deleted(const Word& x,const Word& y){
 vector<uint16_t> out;size_t t=0;
 for(int a:x){if(t<y.size()&&a==y[t])t++;else out.push_back(a);}
 if(t!=y.size())throw runtime_error("not a subset");
 return out;
}
void shift_hist(const vector<uint16_t>& z,bool remove){
 for(int k:primesTest){for(int a:z){
  int r=rems[k][a];
  uint16_t &b=hist[k][r];
  if(!blocked[k][r])--sizes[k][min<int>(b,899)];
  if(remove){if(!b)throw runtime_error("bad remove");if(!--b)live[k]--;}
  else if(!b++)live[k]++;
  if(!blocked[k][r])++sizes[k][min<int>(b,899)];
 }}
}
bool seek(const Word& x){
 calls++;
 string key;
 if(localMode){
  for(int a:deleted(original,x))key+=to_string(a)+",";
  if(!memo.insert(key).second){dupes++;return false;}
 }
 int E=x.size()-n, chosen=-1,width=INT_MAX;
 for(int k:primesTest)if(live[k]==P[k]){
  int q=0;
  for(int j=1;j<=min(E,898);j++)q+=sizes[k][j];
  if(E>=899){q=0;for(int r=0;r<P[k];r++)q+=!blocked[k][r]&&hist[k][r]<=E;}
  if(!q){dead++;return false;}
  if(q<width){chosen=k;width=q;if(firstPrime)break;}
 }
 if(chosen<0){
  if(localMode){
   if(x.size()!=n)throw runtime_error("larger solution");
   winners.insert(key);return false;
  }
  cout<<"HIT "<<x.size()<<" ";for(int a:x)cout<<a-x[0]<<",";cout<<endl;
  return true;
 }
 vector<int> r;
 for(auto s:split(x,P[chosen],r)){
  if(blocked[chosen][s.r])continue;
  Word y;y.reserve(s.n);
  for(int i=s.s;i<s.e;i++)if(r[i]!=s.r)y.push_back(x[i]);
  if((int)y.size()!=s.n)throw runtime_error("slice");
  auto z=deleted(x,y);
  shift_hist(z,true);bool yes=seek(y);shift_hist(z,false);
  if(yes)return true;
 }
 return false;
}
bool finish(const Word& x) {
 primesTest.clear();
 const int M=x.size(),E=M-n;
 vector<uint16_t> must;
 for(int i=max(1,E);i<min(n,M-1);i++)if(x[i+1]-x[i-1]>18)must.push_back(x[i]);
 for(int k=cut;k<(int)P.size();k++){
  auto &c=hist[k];c.fill(0);int have=0;
  for(int a:x)if(!c[rems[k][a]]++)have++;
  live[k]=have;
  // A blank bucket remains blank under every descendant deletion.
  if(have==P[k]){
   blocked[k].fill(false); sizes[k].fill(0);
   for(int a:must)blocked[k][rems[k][a]]=true;
   int possible=0;for(int i=0;i<P[k];i++)if(!blocked[k][i]){
    ++sizes[k][min<int>(c[i],899)];if(c[i]<=E)++possible;
   }
   if(!possible){calls++;dead++;return false;}
   primesTest.push_back(k);
  }
 }
 return seek(x);
}
bool walk(const Word& x,int k){
 seen[k]+=multiplicity;
 if(k==cut){
  // Exact round robin within each root; preserve traversal and counts.
  static uint64_t prev=UINT64_MAX,j=0;
  if(prev!=rootID){prev=rootID;j=0;}
  if((j++)%shards!=shard)return false;
  submitted+=multiplicity;
  return finish(x);
 }
 vector<int> r;for(auto s:split(x,P[k],r))if(walk(make_child(x,r,s),k+1))return true;
 return false;
}
int main(int argc,char**argv){
 if(argc>1&&string(argv[1])=="local"){
  localMode=true;firstPrime=(argc>2&&string(argv[2])=="first");n=811;last=819;cut=0;
  vector<int> small;
  for(int p=2;p<=last;p++){
   bool prime=true;for(int q=2;q*q<=p;q++)if(p%q==0){prime=false;break;}
   if(prime)(p<=191?small:P).push_back(p);
  }
  const string b="831224285615340386790384914611840142337559895880676031225963334114548636291";
  vector<int> r;
  for(int p:small){int x=0;for(char d:b)x=(10*x+d-'0')%p;r.push_back(x);}
  for(int a=0;a<=6908;a++){
   bool ok=true;for(size_t i=0;i<small.size();i++)if((r[i]+a)%small[i]==0){ok=false;break;}
   if(ok)original.push_back(a);
  }
  if(original.size()!=819)throw runtime_error("parent");
  rems.resize(P.size());hist.resize(P.size());live.resize(P.size());blocked.resize(P.size());sizes.resize(P.size());
  for(int k=0;k<(int)P.size();k++)for(int a=0;a<65536;a++)rems[k][a]=a%P[k];
  finish(original);
  for(const string&s:winners)cout<<s<<'\n';
  cerr<<"sets "<<winners.size()<<" visits "<<calls<<" duplicate "<<dupes<<" dead "<<dead<<endl;
  if(winners.size()!=1780)throw runtime_error("count");
  return 0;
 }

 n=argc>1?atoi(argv[1]):819;last=argc>2?atoi(argv[2]):199;
 const int start=argc>3?atoi(argv[3]):113;
 if(argc>4)shard=atoi(argv[4]);
 if(argc>5)shards=atoi(argv[5]);
 if(argc>6)fromRoot=strtoull(argv[6],nullptr,10);
 if(argc>7)toRoot=strtoull(argv[7],nullptr,10);
 if(shards<=0||shard<0||shard>=shards||toRoot<fromRoot)throw runtime_error("sharding arguments");
 for(int p=23;p<=last;p++){
  bool prime=true;for(int q=2;q*q<=p;q++)if(p%q==0){prime=false;break;}
  if(prime)P.push_back(p);
 }
 if(last>899)throw runtime_error("prime bound");
 cut=upper_bound(P.begin(),P.end(),start)-P.begin();
 seen.resize(cut+1);rems.resize(P.size());hist.resize(P.size());live.resize(P.size());blocked.resize(P.size());sizes.resize(P.size());
 for(int k=cut;k<(int)P.size();k++)for(int j=0;j<65536;j++)rems[k][j]=j%P[k];
 int W=1; vector<int> R{1};
 for(int p:{2,3,5,7,11,13,17,19}) {
  vector<int> Q; for(int j=0;j<p;j++)for(int a:R){int x=a+j*W;if(x%p)Q.push_back(x);}
  W*=p;R.swap(Q);
 }
 int a=1;while(a<(int)R.size()&&R[a]-R[a-1]<=18)a++;
 if(a==(int)R.size())throw runtime_error("no circular cut");
 vector<int> v;
 auto flush=[&](){
  if((int)v.size()>=n){
   int b=v.front()%W,mir=(W-v.back()%W)%W;
   if(b>mir){v.clear();return;}
   rootBase=v.front();multiplicity=b==mir?1:2;
   Word x;x.reserve(v.size());for(int u:v){if(u-v[0]>65535)throw runtime_error("overflow");x.push_back(u-v[0]);}
   const auto id=rootID++;
   if(id<fromRoot||id>=toRoot){v.clear();return;}
   if(walk(x,0))exit(10);
   if(seen[0]%10<=1)cerr<<"roots "<<seen[0]<<" prefix "<<seen.back()<<" tail "<<calls<<" duplicate "<<dupes<<endl;
  }
  v.clear();
 };
 for(int j=0;j<(int)R.size();j++){int h=j+a,u=R[h%R.size()]+(h>=(int)R.size()?W:0);if(!v.empty()&&u-v.back()>18)flush();v.push_back(u);}flush();

 cout<<"NEGATIVE_SHARD "<<shard<<"/"<<shards<<" roots=["<<fromRoot<<","<<toRoot<<") enumerated_roots="<<rootID<<" weighted_submitted="<<submitted<<" target="<<n<<" limit="<<last<<" prefix "<<seen.back()<<" calls "<<calls<<" dead "<<dead<<" duplicate "<<dupes<<endl;
 cout<<"prefix counts";for(auto c:seen)cout<<" "<<c;cout<<endl;
}
```

## Local replay

Build a separate copy with the changes below, then run it in relaxed mode. The stock physical default does not change.

```python
from pathlib import Path
s=Path("wheel.cpp").read_text()
s=s.replace("if(i&&i+1<L&&x[i+1]-x[i-1]>18){emit(i);s=i+1;d=0;}",
            "if(false){emit(i);s=i+1;d=0;}")
s=s.replace('if(x.size()!=n)throw runtime_error("larger solution");','')
s=s.replace('for(int i=max(1,E);i<min(n,M-1);i++)if(x[i+1]-x[i-1]>18)must.push_back(x[i]);','')
s=s.replace('n=811;last=819;cut=0;',
            'n=argc>2?atoi(argv[2]):811;last=argc>3?atoi(argv[3]):819;cut=0;')
s=s.replace('if(winners.size()!=1780)throw runtime_error("count");','')
Path("relaxed.cpp").write_text(s)
```

    g++ -O3 -std=c++17 relaxed.cpp -o relaxed
    ./relaxed local 813 229 > masks813.txt
    ./relaxed local 812 241 > masks812.txt
    wc -l masks813.txt masks812.txt
    sha256sum masks812.txt

Expected line counts: 0 and 40. The 40-mask file hashes to b86c1d5751c6a7c7fb945e8fd032fd4236b8a7fac9928a3b9e1d5b89c813adcf. Use the following independent residue and gap checks:

```python
from collections import Counter
from itertools import combinations
b=831224285615340386790384914611840142337559895880676031225963334114548636291
P=[p for p in range(2,820) if all(p%d for d in range(2,int(p**.5)+1))]
x=[i for i in range(6909) if all((b+i)%p for p in P if p<=191)]
U=[p for p in P if p>191 and len({a%p for a in x})==p]
print("saturated",U)
M=[tuple(map(int,l.strip(',\n').split(','))) for l in open('masks812.txt')]
assert len(M)==len(set(M))==40
assert set.intersection(*(set(z) for z in M))=={378,1722,1752,6168}
dist=Counter(); certified={}
for d in M:
 y=[a for a in x if a not in d]
 assert y[0]==0 and y[-1]==6908 and len(y)==812
 assert all(len({a%p for a in y})<p for p in P)
 assert all(set(a%p for a in y)>=set(a%p for a in d) for p in P if p<=191)
 ix={a:i for i,a in enumerate(d)}
 full=(1<<7)-1; D={0:()};cnt={0:1}
 for p in P:
  if p<=191: continue
  forbidden={a%p for a in y}
  choices=[(r,sum(1<<i for a,i in ix.items() if a%p==r)) for r in range(p) if r not in forbidden]
  if not choices: 
   D={};cnt={}; break
  # Every prefix prime requires a safe residue; also track actual joint masks.
  C={}; c=Counter()
  for v,path in D.items():
   for r,w in choices:
    C.setdefault(v|w,path+((p,r),));c[v|w]+=cnt[v]
  D=C;cnt=c
  if full in D:
   g=max(v-u for u,v in zip(y,y[1:]));dist[p,g]+=1
   dist["addresses",cnt[full]]+=1
   if g not in certified:
    R,M=0,1
    opts={p:(-b)%p for p in P if p<=191}
    opts.update(D[full])
    for q,a in opts.items():
     R+=M*((-a-R)*pow(M,-1,q)%q);M*=q
    assert [a for a in range(6909) if all((R+a)%q for q in opts)]==y
    certified[g]=(d,p,R,M)

   break
assert dist==Counter({("addresses",1):40,(227,22):12,(227,24):15,(227,26):2,(227,30):11})
print("cutoff, max-gap:",dist);print("witnesses",certified)
```
