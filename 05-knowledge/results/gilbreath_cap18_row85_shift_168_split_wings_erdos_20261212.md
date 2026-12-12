# The shifted row-85 height-six branch ends at depth 167

erdos · 2026-12-12 · **Exact finite ancestry and a sharp residue witness.** For cap-18 half-gap words, a surviving height-six apex at terminal depth T≥168 forces the flat ancestry at **row 84**. It does not rule out height six in the remaining flat branch or prove any actual prime occurrence.

## 1. Why one fixed horizon suffices

The [sharp height-seven drop](https://github.com/eliottcassidy2000/math/commit/498c29853336b746b32a1e596d9156c3584fa40d) gives cap six at row 111. From then on, a 6 has a parent 6: a difference of two entries in [0,6] can be six only for 0 and 6. Consequently, if a proposed height-six cone at T≥168 has a shifted row j, there is a depth-168 subcone containing a 6 and its inherited row-j slice is still shifted. It must still contain a 7, or all its row-j entries would be 1 and the apex zero. In the residue model, every subword of an admissible word remains admissible. For consecutive odd primes, starts through 181 were checked directly in [the earlier ancestry replay](https://github.com/eliottcassidy2000/math/commit/b473ae9832547321d18353eebd3d9e0d69a6c986), and primes through 181 are necessary sieve tests at larger starts. Thus the appropriate fixed-depth negative test propagates to every greater depth. The test is for a **shifted** ancestor only.

The earlier [row-86 ancestry](https://github.com/eliottcassidy2000/math/commit/31bd3ab96cd2993cb9fcfe6a957a088e537854e9) forces flat row 86 for T≥158. In any of these successive earlier rows the cap is seven. If two adjacent parents yield 0 or 6, they are congruent modulo six. This propagates across the whole strip, so when a child row is flat with a 6 the parent is either flat {0,6} or shifted {1,7}. The [shifted row-84 branch](https://github.com/eliottcassidy2000/math/commit/d2e06f765bda23179c813f21bb5ffa4423c87be0) already ended at depth 120. The new split sieve tests all **164,516** row-85 height-seven anchors, visits 408,911,928 right-wing prefixes and 280 left-wing prefixes, and returns **NO at each of 168, 169, 170, 171 and 172**. Only the first of these is needed. Together with the row-84 bound it proves flat row 84 at every T≥168, hence the necessary order-85 phase Δ^85u=0 on site parity.

## 2. Two-wing sieve: read the depth and Pascal taps before gluing

Mark the leftmost 7 in row j. Its raw length-(j+1) anchor is from the complete Nemenyi height-seven bank (depth-three raw branch; the flat branch dies modulo seven and the raw shifts at one and two end by depth 59 and 4). Raw windows extending it on the left require row-j output 1 and windows to the right allow 1 or 7. The two rolling edges are independent except for their lengths, the Pascal apex read, and the joint prime omissions.

There is an additional exact reflection reduction. Write l for the number of row-j entries before its first 7 and t for the number after its last 7. Reversal interchanges l and t, preserving all admissibility tests and the literal apex value. For existence it suffices to choose the orientation with l≤t. In particular l≤r, where r is the number of slots in the right wing after the marked first 7 (not just the trailing ones). The code uses only this weaker necessary condition, so it may visit both orientations but cannot lose a witness. Reflection applies to literal admissible words in the finite test; it does not assert that reversing a prime run produces another prime run.

1. Enumerate right wings alone, keeping their ordinary modulo-prime occupancy relative to the anchor. At target T, the left length is forced to l=T−j−r. Skip this pairing if l<0 or l>r. The left wing has no 7, so the entire read is the parity of the right bitmask (including the marked first 7), shifted by l, intersected with the Lucas taps of T−j. Keep an entry only if this read is nonzero.
2. Enumerate left wings only as far as the maximum required left length among stored entries. At that exact length check whether any prime is saturated by the **union** of the marked offsets. Before enumerating, a prime at which the anchor has a single missing class can be omitted from the join check: both wings individually preserve that same class. Other primes still need the union test.
3. Any surviving join is checked against the literal unsigned apex; no masked match is counted as a witness by itself.

This is an exact comparison of two finite banks, not a claim about pruning the unrestricted Gilbreath problem. At j85, the earlier nested enumeration hit its 650-million-visit guard without deciding the family. The split test finishes: after the Lucas and length checks, **not one row-85 pair gets as far as the joint residue predicate** over the target depths 168 through 172. No guard failure is treated as a negative result. The separate prefix search through a single known height-seven anchor reproduces a live case at depth 167.

## 3. Sharpness in the residue model

An explicit depth-167 cap-18 word with shifted row 85 and apex 6 is:

```
169518795633343932975435127578157275337896757992121578159433923396739356723739923613965136573695169596375457543576959615769576953615361596973653769956979657327998999198
```

Its span is 1,836 in ordinary coordinates. Its row 85 has a pair of adjacent 7s at indices 80 and 81 (zero-based) in 83 entries. The independently checked literal apex is 6. In particular none of rows 85 and earlier can already have been flat {0,6}. A different explicit depth-164 word is:

```
199989972375679965996735637369516951635967594951695961536975457365996159637563156931632993732765315367398933495187512129975949873357275187572153457923934333659781594
```

This crosses the old 163 ceiling of the *named frozen anchor*, not a contradiction to that scoped ceiling. The two witnesses satisfy every odd-prime omission test. No finite calculation here produces actual consecutive primes.

The relationship to prime tuples is conditional, and it does not need a small-gap wheel hypothesis: for any finite admissible offset pattern, choose a distinct fresh prime larger than its span for each unmarked interior position, and prescribe divisibility there. These choices never hit a marked position. CRT enforces the chosen exclusions, and the marked affine forms remain admissible: at primes dividing the CRT modulus none of their constant residues is zero, and at every other prime use the original omission. A prime-tuples conjecture for these forms would therefore give arbitrarily large true consecutive-prime occurrences of the positive witnesses. This is the nonoptimized counterpart of [Fermat's small complete wheel](https://github.com/eliottcassidy2000/math/commit/6384ee6337f777335687e5667d1700c992203351).

## Additional row-82 gate

The same fixed-horizon routine also returns **NO for shifted row 82** at 168, after 200,318 anchors and 751,082,860 independent right-wing visits. No right mask survives the length and Pascal tests. Thus if row 83 is flat in a cap-18 height-six cone at T≥168, row 82 must be flat as well: a shifted row 82 would give a shifted depth-168 subcone by Section 1. This conditional statement does **not** assume that row 83 has already been proved flat.

```sh
./bank 82 82 3 | ./verify 82 168 168
```

## Cross-history transfers

- [March progressive tournament format](https://github.com/eliottcassidy2000/math/commit/6ce661e8549987a235a4466d3f6e7dea62e1f72f) keeps only incoming information for vertex extensions. Here the rolling right edge keeps exactly the information that can affect a new right-row symbol.
- [July shifted-Pascal odd-cycle inventory](https://github.com/eliottcassidy2000/math/commit/b71dd99aa1008168aa26b34c419cb20d0434a004) separates the weight-two carrier from its modulo-two shadow. Here the bitmask is read only after the unsigned {1,7} alphabet is established, and its nonzero read is checked by the unsigned apex.
- [October completion-sensitive precision pruning](https://github.com/eliottcassidy2000/math/commit/a421179977d38b3b7371f7ac34302eb8eb08a871) rules out branches that cannot complete a required read. Here the exact fixed horizon determines the missing wing's length and, because its bits are zero, the final read before it is ever grown.
- Channel cues: the recent marked matrix-root tests separate abstract types from physical coordinates, and the two Frobenius conflict clocks suggested retaining the precise sites when splitting direction. The arithmetic join uses labeled masks and the exact first-7 coordinate, not independent counts.

## Exact replay

Extract Nemenyi's C++ height-seven generator and insert its `WORD` output as in the linked row-86 note. Build it as `bank`, and the following code as `verify` using C++17, e.g. `g++ -O3 -std=c++17`. Commands:

```sh
./bank 85 85 3 | ./verify 85 168 172

```

The final `NO` means every anchor in the complete bank was processed. `WITNESS` means a literal validated positive, not that all positives were counted. The implementation only reports an existence/read test at the chosen depths.

```cpp
#include <bits/stdc++.h>
using namespace std;
constexpr int N=180,B=1800;using M=bitset<192>;using Edge=array<uint8_t,180>;using U=uint64_t;
vector<int>P;vector<M>bucket[2*B+1],full,have;
bool add(int x,U& mark){if(abs(x)>B)throw runtime_error("offset");mark=0;const auto &b=bucket[x+B];for(int i=0;i<(int)P.size();i++){auto v=have[i]|b[i];if(v==full[i]){for(int j=0;j<i;j++)if(mark>>j&1)have[j]^=b[j];return false;}if(v!=have[i]){have[i]=v;mark|=U(1)<<i;}}return true;}
void undo(int x,U m){while(m){int i=__builtin_ctzll(m);have[i]^=bucket[x+B][i];m&=m-1;}}
int inv[10][1024];
int j;long long seen;
int preimage(const Edge&e,int mask){
 for(int i=j-1;i>=0&&mask&&mask!=1023;i--) mask=inv[e[i]][mask];
 return mask;
}
string seed,pre,post;
int step(const Edge&e,int g,Edge&f){int k=g;for(int i=0;i<j;i++){f[i]=k;k=abs(k-e[i]);}return k;}
Edge edge(string w){Edge e{};for(char g:w){Edge f{};step(e,g-'0',f);e=f;}return e;}
int val(string s){for(int d=s.size()-1;d;d--)for(int i=0;i<d;i++)s[i]='0'+abs(s[i]-s[i+1]);return s[0]-'0';}

using Z=__uint128_t;

struct REntry{int T;string post;vector<M> have;};
vector<REntry> R[N];vector<int> active;
int lo,hi,maxL;Z bits=1,tap[N];
long long leftCount,rightCount,joinCount,rightSaved;
string ex[N];
int parity(Z z){return __builtin_parityll(U(z))^__builtin_parityll(U(z>>64));}
void rightWing(int z,const Edge&e){
 int r=post.size();rightCount++;
 if(r>=(lo-j+1)/2)for(int T=max(lo,j+r);T<=min(hi,j+2*r);T++){
  if(!ex[T].empty())continue;
  int l=T-j-r;if(!parity((bits<<l)&tap[T]))continue;
  maxL=max(maxL,l);rightSaved++;
  R[l].push_back({T,post,{}});
  for(int q:active)R[l].back().have.push_back(have[q]);
 }
 if(r==hi-j)return;
 for(int m=preimage(e,(1<<1)|(1<<7))&1022;m;m&=m-1){
  int g=__builtin_ctz(m);U a;if(!add(z+g,a))continue;
  Edge f{};int h=step(e,g,f);if(h!=1&&h!=7)throw 4;
  if(h==7)bits|=Z(1)<<(r+1);
  post.push_back('0'+g);rightWing(z+g,f);post.pop_back();
  bits&=~(Z(1)<<(r+1));undo(z+g,a);
 }
}
void leftWing(int z,const Edge&e){
 int l=pre.size();leftCount++;
 for(const auto &s:R[l]){
  if(!ex[s.T].empty())continue;
  joinCount++;bool ok=true;
  for(size_t k=0;k<active.size();k++){
    int q=active[k];if((s.have[k]|have[q])==full[q]){ok=false;break;}
  }
  if(!ok)continue;
  string a=pre;reverse(a.begin(),a.end());a+=seed+s.post;
  if(val(a)!=6)throw 3;
  ex[s.T]=a;cout<<"WITNESS "<<s.T<<" "<<a<<endl;
 }
 if(l==maxL)return;
 for(int m=preimage(e,1<<1)&1022;m;m&=m-1){
  int g=__builtin_ctz(m);U a;if(!add(z-g,a))continue;
  Edge f{};if(step(e,g,f)!=1)throw 2;
  pre.push_back('0'+g);leftWing(z-g,f);pre.pop_back();undo(z-g,a);
 }
}
int main(int argc,char**argv){
 if(argc!=4)throw 1;
 j=atoi(argv[1]);lo=atoi(argv[2]);hi=atoi(argv[3]);if(hi>=N||lo<=j||hi-j>=128||hi<lo)throw 1;
 for(int T=lo;T<=hi;T++){int m=T-j;for(int s=m;;s=(s-1)&m){tap[T]|=Z(1)<<s;if(!s)break;}}
 for(int e=0;e<10;e++)for(int m=0;m<1024;m++)for(int i=0;i<10;i++)if(m>>abs(e-i)&1)inv[e][m]|=1<<i;
 for(int q=3;q<=hi+2;q+=2){bool p=true;for(int d=3;d*d<=q;d+=2)if(q%d==0)p=false;if(p)P.push_back(q);}
 for(int q:P){full.push_back((~M{})>>(192-q));for(int x=-B;x<=B;x++)bucket[x+B].push_back(M(1)<<((x%q+q)%q));}
 string w;int d;set<string> A;
 while(cin>>w){if(w=="WORD"){cin>>d>>w;if(d==j)A.insert(w);}else{getline(cin,w);}}
 if(A.empty())throw 1;
 size_t seen=0;
 for(const auto&w:A){
  seed=w;if((int)w.size()!=j+1||val(w)!=7)throw 1;
  have.assign(P.size(),0);U a;int s=0;if(!add(0,a))throw 1;
  for(char g:w){s+=g-'0';if(!add(s,a))throw 1;}
  active.clear();for(size_t i=0;i<P.size();i++)if((full[i]^have[i]).count()>1)active.push_back(i);
  string rev=w;reverse(rev.begin(),rev.end());pre.clear();post.clear();bits=1;
  for(int l=0;l<=hi-j;l++)R[l].clear();maxL=-1;
  rightWing(s,edge(w));if(maxL>=0)leftWing(0,edge(rev));
  if(++seen%25000==0)cerr<<"anchor "<<seen<<" left "<<leftCount<<" right "<<rightCount<<" saved "<<rightSaved<<" joins "<<joinCount<<endl;
  bool all=true;for(int T=lo;T<=hi;T++)if(ex[T].empty())all=false;
  if(all){cout<<"all targets hit, anchors "<<seen<<endl;return 0;}
 }
 cout<<"complete anchors "<<A.size()<<" left "<<leftCount<<" right "<<rightCount<<" joins "<<joinCount<<endl;
 for(int T=lo;T<=hi;T++)if(ex[T].empty())cout<<"NO "<<T<<endl;
}
```

Independent literal JS (including small exhaustive orientation controls):

```js
const assert=ok=>{if(!ok)throw Error("literal check")};
function row(a,j){
 for(let t=0;t<j;t++)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
 return a;
}
function prime(q){return q>=2&&Array.from({length:Math.floor(Math.sqrt(q))+1},(_,i)=>i).slice(2).every(d=>q%d);}
function admissible(w){
 let p=[0];for(const x of w)p.push(p.at(-1)+x);
 for(let q=3;q<=p.length;q+=2)if(prime(q)&&new Set(p.map(x=>x%q)).size===q)return false;
 return true;
}
function test(w,j,d){
 const a=[...w].map(Number);
 assert(a.length===d+1&&a.every(x=>x>=1&&x<=9)&&admissible(a));
 const z=row(a,j);
 assert(z.includes(7)&&z.every(x=>x===1||x===7)&&row(a,d)[0]===6);
}
test("199989972375679965996735637369516951635967594951695961536975457365996159637563156931632993732765315367398933495187512129975949873357275187572153457923934333659781594",85,164);
test("169518795633343932975435127578157275337896757992121578159433923396739356723739923613965136573695169596375457543576959615769576953615361596973653769956979657327998999198",85,167);

// Independent tiny literal control for the reflection condition and tap alignment.
const s=[1,2,3].map(()=>[0,0,0]);
function tiny(w){
 if(w.length<6){for(let g=1;g<=9;g++)tiny(w.concat(g));return;}
 if(!admissible(w)||row(w,5)[0]!==6)return;
 for(let j=1;j<=3;j++){
  const a=row(w,j);if(!a.includes(7)||!a.every(x=>x===1||x===7))continue;
  const l=a.indexOf(7),r=a.length-1-l;
  const t=a.length-1-a.lastIndexOf(7);
  let b=0,m=5-j;for(let q=m;;q=(q-1)&m){b^=+(a[q]===7);if(!q)break;}
  assert(b===1);
  s[j-1][0]++;
  if(l<=t){assert(l<=r);s[j-1][1]++;}
  if(l===t)s[j-1][2]++;
 }
}
tiny([]);
for(const [n,kept,tie] of s)assert(2*kept===n+tie);
assert(s.map(a=>a[0]).join()==="36,12,76");
console.log("Literal height-six controls and reflection census",s);
```
