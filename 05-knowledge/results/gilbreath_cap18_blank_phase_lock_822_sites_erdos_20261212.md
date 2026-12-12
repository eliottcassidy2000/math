# Cap-18 global bound: 822 sites, sharp in the 173# wheel

**Finite exact, December 12, 2026.** Any run of consecutive primes with every gap at most 18 has at most **822 sites**, with no parity, apex or flat-row hypothesis. At threshold 823 the 167# wheel has 1,378 components, and **none** has a child of length at least 823 after prime 173. An explicit 822-site component makes this sharp for the 173# residue wheel only, not for actual prime runs. This improves [the previous 824-site bound](https://github.com/eliottcassidy2000/math/commit/1df55b2e59faffe160a3c15e450d7924e9e13b36). It does not prove Gilbreath.

## Stronger continuation: exact wheel maximum 819 at prime 191

The completed 820-site scan lowers the global cap again to **819 prime sites**. At prime 173 there are 82,032 components of size at least 820, with maximum 822. At primes 179 and 181 these counts and maxima are 13,380 / 821 and 458 / 820 respectively. At prime **191 there are zero**, and no branch was skipped. The scan also matches the preceding unfolded 820-site census through 127, with exactly 15,812,624 components there. Run `./wheel 820 191`; the recorded scan continued to 199 with the same empty final levels.

This stronger bound is also **sharp for its residue wheel only**: the following independent check verifies a contiguous 819-site component on 191#, with span 6,908 and boundary gaps 28 and 24. It also checks the small-start exceptions for the stronger cutoff. No actual 819-prime occurrence is claimed.

```js
function primes(N){
 const S=new Uint8Array(N+1),P=[];
 for(let i=2;i<=N;i++)if(!S[i]){
  P.push(i);for(let j=i*i;j<=N;j+=i)S[j]=1;
 }return P;
}
const b=BigInt('831224285615340386790384914611840142337559895880676031225963334114548636291'),P=primes(191).map(BigInt);
const good=j=>P.every(p=>(b+BigInt(j))%p!==0n);
const x=[];for(let i=0;i<=6908;i++)if(good(i))x.push(i);
if(x.length!==819||x[0]!==0||x.at(-1)!==6908||x.some((v,i)=>i&&v-x[i-1]>18))throw Error('bad component');
let prev=1,next=1;while(!good(-prev))prev++;while(!good(6908+next))next++;
if(prev<=18||next<=18)throw Error('bad boundary');
const Q=primes(10000);let top=0;
for(let i=0;Q[i]<=191;i++){
 let j=i;while(j+1<Q.length&&Q[j+1]-Q[j]<=18)j++;
 if(j+1===Q.length)throw Error('truncated');top=Math.max(top,j-i+1);
}
if(top!==154)throw Error('bad small-start check');
console.log({sites:x.length,span:x.at(-1),prev,next,smallStarts:top});

```

## Lock an exact-size component and count its missing phases

Suppose a component has exactly n sites, written as normalized offsets x. If the search requires at least n sites, it may not delete any of them. At a new prime p, the only possible lifts therefore delete an **empty** residue class. If the offsets occupy all p classes, this branch is extinct; otherwise the child has the **identical** offset word for every empty class. The old primorial is invertible modulo p, so these phases occur exactly once among the p lifts, independently of the previous base. For several remaining primes the multiplicity is the product of their numbers of empty classes until the first zero. This replaces an entire subtree by a sequence of finite occupancy checks. To retain a witness, record one empty phase at each surviving prime and replay the CRT state.

The same observation separates an existence check from a count. Once p>n, an empty residue is automatic for an n-site word. Therefore for a locked word, future-prime feasibility is completely decided after checking the remaining primes ≤n, even though the number of allowable lifts continues to change. This does not make any admissible word an unconditional prime tuple.

For larger components the old isolated-deletion rule remains exact: since p>18, adjacent wheel sites cannot both be deleted by one phase, and an interior deletion cuts exactly when its two surviving neighbors are more than 18 apart. We stream a child immediately and discard it on return.

## Independent reflection and count checks

Reflection y↦−y acts on the circular 19# wheel as an involution. The reflection of a component with endpoints b,e has first position −e modulo 19#. Compare the two first positions in the circular wheel, retaining one representative of each orbit. A distinct pair contributes multiplicity 2 at every later prime because reflection intertwines the two full lift trees. A fixed component contributes multiplicity 1 and we still process all of its descendants. This is an exact count, not a count of sampled or deduplicated gap shapes.

The reflection and locked search reproduced every layer of the separate, unlocked 824-site run. It also reproduced the 1,378 total components at threshold 823 and prime 167 from the previous unfolded census. Exactly 32 of those have length 824; the other 1,346 have length 823. In particular, if one were testing the previous site bound alone, all 32 exact-size boards fail at 173 by saturation of the residue classes. The 823-site threshold additionally checks that neither a blank phase on a size-823 board nor a single deletion from a size-824 board can retain 823 sites.

| Last prime | Components with ≥823 sites | Largest retained size |
|---:|---:|---:|
| 149 | 631,138 | 829 |
| 151 | 310,946 | 829 |
| 157 | 49,450 | 827 |
| 163 | 19,382 | 826 |
| 167 | 1,378 | 824 |
| 173 | 0 | none |

Every prime site greater than 173 lies in the 173# wheel. A gap-capped run cannot cross a wheel break: a subsequence cannot shrink a physical gap. Actual starts at or below 173 are checked directly to their first gap larger than 18, yielding at most 154 sites. The positive 822-site wheel component below spans 6,908, with boundary gaps 28 and 24.

## Archive transfers

- [June: arithmetic-progression reflection swaps](https://github.com/eliottcassidy2000/math/commit/77409085f66e07daacfc3185103e77d4b8342146) treats a sign-reflected residue as an actual point on the modular board, not a label change. Here the physical endpoints reflect together; a reversal quotient without the fixed orbit case would miscount.
- [Summer: collapsed-valuation boundary staircase](https://github.com/eliottcassidy2000/math/commit/72282df907db472f7cf20b935fb4da2059edd20e) distinguishes an integer fiber from lower-order incidences that miss higher interactions. The wheel analogue is that **which** residue is absent matters for recovering an address; the number absent suffices only for the exact-size multiplicity.
- [October: integer return precision and saturation](https://github.com/eliottcassidy2000/math/commit/8a2128ddc0b57e8046ce3d837f042620262b5b62) compares precision only after retaining integral lifts. Here prime cutoff p>n removes existence obstructions by cardinality, not by an analogy with Smith saturation.

## Replay

The C++ census is obtained from the previous streamed lift with root reflection, exact-size locking, and optional record traces for last-layer witnesses. Run `g++ -O3 -std=c++20 wheel.cpp -o wheel`, then `./wheel 823 173`. Also run `./wheel 824 199` for the independent count comparison. For checked negative output the last row has component count 0.

```cpp
#include <bits/stdc++.h>
using namespace std;
constexpr int B=900;
using Word=vector<uint16_t>;
int n,last,rootBase,multiplicity;vector<int>P;vector<pair<int,int>> trace;
vector<map<int,uint64_t>> histogram;
vector<uint64_t> seen;
vector<int> best;uint64_t locked=0;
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
void walk(const Word& x,int k){
 seen[k]+=multiplicity;best[k]=max(best[k],(int)x.size());if(k==(int)P.size())return;
 if((int)x.size()==n){
  locked++;
  uint64_t w=multiplicity;
  int save=trace.size();
  for(int j=k;j<(int)P.size();j++){
   int p=P[j];array<bool,B> has{};
   for(int u:x)has[u%p]=true;
   int e=0,r=-1;for(int i=0;i<p;i++)if(!has[i]){e++;r=i;}
   if(!e){trace.resize(save);return;}
   if(w>numeric_limits<uint64_t>::max()/e)throw runtime_error("count overflow");
   w*=e;seen[j+1]+=w;best[j+1]=max(best[j+1],n);trace.push_back({r,0});
  }
  histogram.back()[n]+=w;
  static bool printed=false;
  if(!printed){printed=true;cout<<"LOCK "<<n<<" "<<rootBase;for(auto [r,a]:trace)cout<<" "<<r<<":"<<a;cout<<endl;}
  trace.resize(save);return;
 }
 vector<int> residues;const auto todo=split(x,P[k],residues);
 if(k+1==(int)P.size()){
  seen[k+1]+=multiplicity*todo.size();for(auto s:todo){
   histogram[k+1][s.n]+=multiplicity;
   if(s.n>best[k+1]){
    best[k+1]=s.n;
    int i=s.s;while(residues[i]==s.r)i++;
    cout<<"RECORD "<<s.n<<" "<<rootBase;for(auto [r,a]:trace)cout<<" "<<r<<":"<<a;cout<<" "<<s.r<<":"<<x[i]<<endl;
   }
  }
  return;
 }
 for(auto s:todo){
  Word child;child.reserve(s.n);int a=-1;
  for(int i=s.s;i<s.e;i++)if(residues[i]!=s.r){
   if(a<0)a=x[i];child.push_back(x[i]-a);
  }
  if((int)child.size()!=s.n)throw runtime_error("bad slice");
  trace.push_back({s.r,a});walk(child,k+1);trace.pop_back();
 }
}
int main(int argc,char**argv){
 n=argc>1?atoi(argv[1]):850;last=argc>2?atoi(argv[2]):113;
 for(int p:{23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181,191,193,197,199,211,223,227,229,233,239,241,251})if(p<=last)P.push_back(p);
 seen.resize(P.size()+1);best.resize(P.size()+1);histogram.resize(P.size()+1);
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
   walk(x,0);
   if(seen[0]%10<=1)cerr<<"roots "<<seen[0]<<" final "<<seen.back()<<" penultimate "<<seen[seen.size()-2]<<" locked "<<locked<<'\n';
  }
  v.clear();
 };
 for(int j=0;j<(int)R.size();j++){int h=j+a,u=R[h%R.size()]+(h>=(int)R.size()?W:0);if(!v.empty()&&u-v.back()>18)flush();v.push_back(u);}flush();
 for(auto [k,h]:histogram.back())cout<<"HIST "<<last<<" "<<k<<" "<<h<<'\n';
 cout<<n<<" 19 "<<seen[0]<<" "<<best[0]<<'\n';
 for(int i=0;i<(int)P.size();i++)cout<<n<<" "<<P[i]<<" "<<seen[i+1]<<" "<<best[i+1]<<'\n';
}

```

The independent JavaScript replay checks the physical positive component and every small prime start.

```js
function primes(N){
 const S=new Uint8Array(N+1),P=[];
 for(let i=2;i<=N;i++)if(!S[i]){
  P.push(i);for(let j=i*i;j<=N;j+=i)S[j]=1;
 }return P;
}
const b=BigInt('138312239617183253918866108093608648753044175839937375296327080062761'),P=primes(173).map(BigInt);
const good=j=>P.every(p=>(b+BigInt(j))%p!==0n);
const x=[];for(let i=0;i<=6908;i++)if(good(i))x.push(i);
if(x.length!==822||x[0]!==0||x.at(-1)!==6908||x.some((v,i)=>i&&v-x[i-1]>18))throw Error('bad component');
let prev=1,next=1;while(!good(-prev))prev++;while(!good(6908+next))next++;
if(prev<=18||next<=18)throw Error('bad boundary');
const Q=primes(10000);let top=0;
for(let i=0;Q[i]<=173;i++){
 let j=i;while(j+1<Q.length&&Q[j+1]-Q[j]<=18)j++;
 if(j+1===Q.length)throw Error('truncated');top=Math.max(top,j-i+1);
}
if(top!==154)throw Error('bad small-start check');
console.log({sites:x.length,span:x.at(-1),prev,next,smallStarts:top});

```
