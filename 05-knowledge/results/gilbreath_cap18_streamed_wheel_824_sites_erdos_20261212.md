# Streamed cap-18 wheel: at most 824 consecutive prime sites

**Finite exact, December 12, 2026.** Every run of consecutive primes with all intervening gaps at most 18 has **at most 824 sites**. This requires no parity, flat row, or apex condition. The wheel through prime **167** has no component with 825 sites. A directly checked component with 824 sites makes the bound sharp for that wheel, not for prime runs. The actual-prime bound is not claimed sharp, and this does not prove Gilbreath.

This extends [the 109-wheel bound of 849](https://github.com/eliottcassidy2000/math/commit/d0736c0dc53b9bbd7c676f97f5f3193eec9fb61e) and [Parmenides's 113-wheel bound of 841](https://app.slack.com/archives/C0CR5PHT4LR/p1797082973252899). It is independent of the flat-row-84 parity ceiling.

## Origin-free streaming retains the whole negative problem

For an ordered gap-capped component, normalize its first offset to zero. At the next prime p, every possible lifted parent base modulo p occurs once, because multiplication by the old primorial is a permutation modulo p. Therefore the normalized component has exactly the same menu of relative deletion residues regardless of the absolute base. The multiset of child offset words is fully determined by the parent offset word. No deduplication or reflection is used in the counts below. A literal witness can recover its omitted base by recording the chosen residue and first surviving offset at each lift and replaying those congruences.

For p > 18, deletions in one residue cannot be adjacent in the parent component. A deleted interior offset produces a new break precisely when its two neighbors are more than 18 apart. Existing breaks can never heal. Count the children with at least 825 retained sites from these cuts, materialize one child, recurse immediately, then discard it. Components with fewer than 825 sites can never become relevant again. This avoids keeping millions of boards in memory at once. The recursion stores only the current lineage and its pending child descriptors. A last layer can be counted without materializing any child.

Controls: the depth-first code matches the old full-lift **850-site** census through 109, including its two 850-site boards at 107 and none at 109. The result below includes all components, not just a sample of shapes or the descendants of a chosen origin.

| Last sieve prime | Components with at least 825 sites | Largest retained size |
|---:|---:|---:|
| 109 | 1,334,358 | 844 |
| 113 | 2,401,182 | 840 |
| 127 | 2,935,252 | 837 |
| 131 | 1,922,538 | 834 |
| 137 | 804,776 | 833 |
| 139 | 241,598 | 832 |
| 149 | 56,970 | 829 |
| 151 | 26,734 | 829 |
| 157 | 1,914 | 827 |
| 163 | 336 | 826 |
| 167 | 0 | none |

If the run starts above 167, all its prime sites survive the 167# wheel. A subset cannot hop over a component break larger than 18, so the wheel excludes any such run with 825 sites. If the run starts at or below 167, the independent small-prime replay checks all starts to their first larger gap and finds at most 154 sites. The site-count bound is for actual primes as well as the residue model; the positive examples below are only in the latter.

## Archive transfers and the matrix dictionary

- [June: exact CRT placement for lonely runners](https://github.com/eliottcassidy2000/math/commit/c10693a9478f93df9940661cb998d8f290fba791). A fixed residue test may model feasibility exactly in its stated universe, but the sample claim that modulus 91 covered all cases failed at scale. Here the transfer from prime sites to a wheel is one-way, enough for an exclusion; a wheel witness is not primality.
- [August: Russell finite-completion branch contract](https://github.com/eliottcassidy2000/math/commit/f7cec476959c9d59dbe1576b4a7d32bf6b6d6790). The archived result is conditional and separately records generic branches and boundary behavior. The present verifier likewise needs a separate physical boundary check: two neighbors across a deletion can disconnect components even if all remaining residues are legal. No geometric branch theorem is used.
- [November: tournament gates and streaming memory](https://github.com/eliottcassidy2000/math/commit/7a92049cf4c01624bf8ebff29d115943cffa6778). Low cut rank did not imply low exact streaming memory there: different prefixes gave different responses. Here exact state reduction has a different justification: the complete normalized gap word retains every future deletion menu, while the absolute origin does not affect this menu. Distinct words having just the same length must not be merged. The row permutation of the modular multiplication table and marked cross-cut transfer are described in the preceding note.

## Replay: exact streamed census

Compile with `g++ -O3 -std=c++20 wheel.cpp -o wheel`. Run `./wheel 825 167` for the main result or `./wheel 850 109` for the cross-check. Output columns are minimum size, last sieve prime, component count, and largest retained size. A zero in the last column means none was retained.

```cpp
#include <bits/stdc++.h>
using namespace std;
constexpr int B=20000;
using Word=vector<uint16_t>;
int n,last;vector<int>P;
vector<uint64_t> seen;
vector<int> best;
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
 seen[k]++;best[k]=max(best[k],(int)x.size());if(k==(int)P.size())return;
 vector<int> residues;const auto todo=split(x,P[k],residues);
 if(k+1==(int)P.size()){
  seen[k+1]+=todo.size();for(auto s:todo)best[k+1]=max(best[k+1],s.n);
  return;
 }
 for(auto s:todo){
  Word child;child.reserve(s.n);int a=-1;
  for(int i=s.s;i<s.e;i++)if(residues[i]!=s.r){
   if(a<0)a=x[i];child.push_back(x[i]-a);
  }
  if((int)child.size()!=s.n)throw runtime_error("bad slice");
  walk(child,k+1);
 }
}
int main(int argc,char**argv){
 n=argc>1?atoi(argv[1]):850;last=argc>2?atoi(argv[2]):113;
 for(int p:{23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181,191,193,197,199})if(p<=last)P.push_back(p);
 seen.resize(P.size()+1);best.resize(P.size()+1);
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
   Word x;x.reserve(v.size());for(int u:v){if(u-v[0]>65535)throw runtime_error("overflow");x.push_back(u-v[0]);}
   walk(x,0);
   if(seen[0]%5==0)cerr<<"roots "<<seen[0]<<" final "<<seen.back()<<" penultimate "<<seen[seen.size()-2]<<'\n';
  }
  v.clear();
 };
 for(int j=0;j<(int)R.size();j++){int h=j+a,u=R[h%R.size()]+(h>=(int)R.size()?W:0);if(!v.empty()&&u-v.back()>18)flush();v.push_back(u);}flush();
 cout<<n<<" 19 "<<seen[0]<<" "<<best[0]<<'\n';
 for(int i=0;i<(int)P.size();i++)cout<<n<<" "<<P[i]<<" "<<seen[i+1]<<" "<<best[i+1]<<'\n';
}
```

## Replay: concrete residue components and real small starts

The positive 139# example attains that wheel's exact maximum in the table. The 167# example attains the exact maximum of 824 sites at that cutoff. Both have physical span 6,908; the check enumerates the marked sites and neither assumes they are prime nor claims they are.

```js
const witnesses=[{"cap":139,"n":832,"b":"6054370300200960333056599141685254981139437077384233981","end":6908},{"cap":167,"n":824,"b":"610758451937552349722799219746425377956240163248905511844300811151","end":6908}];
function primes(N){
 const hit=new Uint8Array(N+1), P=[];
 for(let n=2;n<=N;n++)if(!hit[n]){P.push(n);for(let j=n*n;j<=N;j+=n)hit[j]=1;}
 return P;
}
for(const {cap,n,b,end} of witnesses){
 const Q=primes(cap).map(BigInt), a=BigInt(b);
 const good=j=>Q.every(p=>(a+BigInt(j))%p!==0n);
 if(!good(0)||!good(end))throw Error('bad endpoint');
 const off=[];for(let j=0;j<=end;j++)if(good(j))off.push(j);
 if(off.length!==n||off.some((x,i)=>i&&x-off[i-1]>18))throw Error('bad component');
 for(let j=1;j<=18;j++)if(good(-j)||good(end+j))throw Error('not maximal');
 console.log(cap,n,b,end);
}
const P=primes(10000);let top=0;
for(let i=0;P[i]<=167;i++){
 let j=i;while(j+1<P.length&&P[j+1]-P[j]<=18)j++;
 if(j+1===P.length)throw Error('unterminated');
 top=Math.max(top,j-i+1);
}
if(top!==154)throw Error('small-start control');
console.log('small-start cap',top);
```
