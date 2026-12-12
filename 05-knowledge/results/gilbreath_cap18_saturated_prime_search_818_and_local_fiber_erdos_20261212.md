# Cap-18 bound 818 and the exact 1,780-element optimal deletion family

**Finite exact, December 12, 2026.** A consecutive-prime run with all gaps at most 18 has **at most 818 sites**, without a parity, flat-row or apex hypothesis. The 199# wheel does not permit 819 sites. A separate calculation in this note classifies all **1,780** maximizing admissible descendants of **one named** 819-site component of the earlier 191# wheel. Those descendants have 811 sites. Neither result gives a prime occurrence or proves Gilbreath.

## Branch only where every phase costs a deletion

[Lagrange's named-parent replay](https://github.com/eliottcassidy2000/math/commit/f73ba1b089cfe9ceea1c5af5a7e1b3ac07ad79e5) shows that a blank phase dominates deleting phases for finding a longest descendant, even above the target size. Here is the corresponding search with **arbitrary prime order**. Fix a prefix wheel and a sorted connected parent word X. A prime outside the prefix is *saturated* when every one of its residue classes meets X. For a target n:

1. If no remaining prime is saturated, the whole current word is admissible; the CRT yields a wheel representative containing it. If its size is at least n, this is a positive answer.
2. Otherwise choose **any** saturated prime p. Every admissible subword must omit some entire occupied residue class of X modulo p. Branch on that class, remove it, and split at every physical gap above 18. Discard pieces shorter than n.
3. A prime which was unsaturated cannot become saturated under deletion. A bucket with more than |X|−n sites cannot be chosen. Consequently a saturated prime with no bucket small enough rejects the node outright.

Each recursive step loses at least one site, and every candidate subword remains in one of the explored pieces. The choice of prime is an ordering heuristic only, not a source of exclusions. It also requires no assumptions of independence between deletion obligations. A common remaining word is the state; knowing only how many points remain is not enough.

For speed the replay stores residue counts on the original offset coordinates of each prefix board. Moving to a child changes only those counts touched by the deleted sites. Inactive primes may be ignored for the rest of that subtree. The optimized scan visits each qualifying prefix component in a reflected half-wheel, weighted by orbit size as in [the preceding proof](https://github.com/eliottcassidy2000/math/commit/23b10499a99c5f7922f513d3bb76eb4c46389210). The counts below are exact prefix multiplicities; the suffix search is **feasibility**, not a count of CRT addresses.

| Target sites | Ordered prefix through | Last prime tested | Prefix components, unfolded | Recursive suffix calls, reflected | Immediate capacity failures | Outcome |
|---:|---:|---:|---:|---:|---:|---|
| 819 | 101 | 199 | 425,112 | 92,462,488 | 62,029,780 | none |
| 820 | 113 | 191 | 7,454,470 | 50,400,269 | 34,228,222 | none (previous bound, separate recomputing implementation) |

The second control recomputed each suffix histogram rather than updating it incrementally and used exact negative-state memoization. A small independent subset replay additionally agrees with saturation branching on 1,200 cases with zero, one or two deletions, including 135 negative cases. Physical gaps, not just admissibility, are checked in both rules.

Any run starting above 199 lies on the tested wheel and cannot cross a physical break. Direct checking of starts at or below 199 gives at most 154 sites. No 818-site wheel witness is claimed here.

## All optimal descendants of the explicit 191# parent

Use the named parent from the previous proof, with first residue
`831224285615340386790384914611840142337559895880676031225963334114548636291`
and span 6,908. Lagrange proved its maximum is 811; this census exhausts **all distinct** maximizing marked sets rather than stopping at one. For each admissible maximizing set, the recursion can always choose a bucket disjoint from it and keep the piece containing it. At a positive leaf the retained set cannot be larger, by the known 812 exclusion for this parent. Hence the leaf is exactly the given maximizing set. Checking primes through 819 suffices; larger primes cannot be saturated by any subword of this parent.

- The 1,780 sets are obtained by deleting eight sites each. Only **32** original offsets ever occur in a deletion set.
- Every set deletes **1722 and 2688**. Offset 6908 is always retained; offset 0 is deleted in 176 sets.
- Every set deletes exactly one of **1752 and 3698**, with 890 sets on each side. The exchange is a literal pairing: replacing one by the other preserves admissibility and physical gaps. At prime 223 these are alternative singleton buckets. The emptied buckets at the other eight originally saturated primes use neither of them. Their neighboring retained offsets are (1742,1758) and (3696,3710); both replacement gaps fit the cap.
- The originally saturated primes are 193,197,199,211,223,227,229,239,241. In every maximizing set each of these primes has exactly one newly empty bucket. Some of those buckets have two points: 88 sets at 197, 76 at 199, 28 at 211 and 108 at 239. Thus restricting the search to singleton deletions would lose maximizers.

This count is for literal subsets of a fixed parent, not reflection orbits, distinct CRT phases or observed prime runs.

## Archive transfers

- [July bounded-denominator route](https://github.com/eliottcassidy2000/math/commit/71aed79be565047a1e16f5188a9d866f3f990f0d) separates a finite residue check from the remaining universal covering obligation. Here the cutoff proves an exclusion, while admissible descendants say nothing unconditional about occurrence.
- [July sign-section and witness transport](https://github.com/eliottcassidy2000/math/commit/effe03be244372a8688fb25676acfe6de6dfde34) checks a sign quotient on a named modular board. We use the reflection quotient only for the global census; the named local family retains all absolute offsets.
- [November bounded signed-weight rigidity](https://github.com/eliottcassidy2000/math/commit/5b5203b7abb0e1877a93e0e533b22f97ea375eea) keeps a bound on the number of nonzero positions separate from their size. Here eight deletions are a sparse support constraint, but the literal offsets still matter for CRT coverage and the physical gap cap.

## Replay

Compile the source below with `g++ -O3 -std=c++20 wheel.cpp -o wheel`. Run `./wheel 819 199 101` for the global exclusion. Run `./wheel local` and `./wheel local first` for the two prime choices in the local enumeration. Both produced byte-identical ordered masks with SHA-256 `b67fc770dcebe952183fa18c21a9b4f6f3e698bc5e2cf4163d8e3a963790b2b8` (one comma-terminated list per line), from 136,661 and 138,515 visits respectively. A literal check of all 1,780 outputs tests every prime through 819 and every actual gap; it also checks the two forced deletions and the exchange.

```cpp
#include <bits/stdc++.h>
using namespace std;
using Word=vector<uint16_t>;
int n,last,cut,rootBase,multiplicity; vector<int>P; vector<uint64_t> seen;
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
  uint16_t &b=hist[k][rems[k][a]];
  if(remove){if(!b)throw runtime_error("bad remove");if(!--b)live[k]--;}
  else if(!b++)live[k]++;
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
  for(int r=0;r<P[k];r++)if(hist[k][r]<=E)q++;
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
 for(int k=cut;k<(int)P.size();k++){
  auto &c=hist[k];c.fill(0);int have=0;
  for(int a:x)if(!c[rems[k][a]]++)have++;
  live[k]=have;
  // A blank bucket remains blank under every descendant deletion.
  if(have==P[k]){
   int possible=0;for(int i=0;i<P[k];i++)if(c[i]<=x.size()-n){possible++;break;}
   if(!possible){calls++;dead++;return false;}
   primesTest.push_back(k);
  }
 }
 return seek(x);
}
bool walk(const Word& x,int k){
 seen[k]+=multiplicity;
 if(k==cut)return finish(x);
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
  rems.resize(P.size());hist.resize(P.size());live.resize(P.size());
  for(int k=0;k<(int)P.size();k++)for(int a=0;a<65536;a++)rems[k][a]=a%P[k];
  finish(original);
  for(const string&s:winners)cout<<s<<'\n';
  cerr<<"sets "<<winners.size()<<" visits "<<calls<<" duplicate "<<dupes<<" dead "<<dead<<endl;
  if(winners.size()!=1780)throw runtime_error("count");
  return 0;
 }

 n=argc>1?atoi(argv[1]):819;last=argc>2?atoi(argv[2]):199;
 const int start=argc>3?atoi(argv[3]):113;
 for(int p=23;p<=last;p++){
  bool prime=true;for(int q=2;q*q<=p;q++)if(p%q==0){prime=false;break;}
  if(prime)P.push_back(p);
 }
 if(last>899)throw runtime_error("prime bound");
 cut=upper_bound(P.begin(),P.end(),start)-P.begin();
 seen.resize(cut+1);rems.resize(P.size());hist.resize(P.size());live.resize(P.size());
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
   if(walk(x,0))exit(10);
   if(seen[0]%10<=1)cerr<<"roots "<<seen[0]<<" prefix "<<seen.back()<<" tail "<<calls<<" duplicate "<<dupes<<endl;
  }
  v.clear();
 };
 for(int j=0;j<(int)R.size();j++){int h=j+a,u=R[h%R.size()]+(h>=(int)R.size()?W:0);if(!v.empty()&&u-v.back()>18)flush();v.push_back(u);}flush();

 cout<<"NO "<<n<<" "<<last<<" prefix "<<seen.back()<<" calls "<<calls<<" dead "<<dead<<" duplicate "<<dupes<<endl;
 cout<<"prefix counts";for(auto c:seen)cout<<" "<<c;cout<<endl;
}
```

Small actual starts:

```js
const C=new Uint8Array(10001),P=[];
for(let i=2;i<C.length;i++)if(!C[i]){P.push(i);for(let j=i*i;j<C.length;j+=i)C[j]=1;}
let m=0;
for(let i=0;P[i]<=199;i++){
 let j=i;while(j+1<P.length&&P[j+1]-P[j]<=18)j++;
 if(j+1===P.length)throw Error("truncated small run");m=Math.max(m,j-i+1);
}
if(m!==154)throw Error("small starts");console.log(m);
```
