# Eight quartic tracks: unique minimum span and a saturated CRT palette

For f(j)=j⁴+3j and the wheel P={3,5,7,11}, extend the [six- and seven-track census](https://github.com/eliottcassidy2000/math/blob/5807d59fa90415c12a062e71bc944dd514ca5498/research/gilbreath-quartic-six-seven-tracks-four-primes-minimum-span.md). All offsets are distinct even integers normalized so their minimum is zero. Stopping means: for every intercept b there is an index j at which every offset gives a value divisible by at least one prime in the wheel. No conclusion about primality follows at live checkpoints.

**Exact results.**
- The first eight-track span is **38**, with just one palette D={0,2,6,8,30,32,36,38}. It is self-reflected, and its sharp worst-intercept horizon is 1,155 indices (at most 1,154 live indices). At b=13 the only killed index mod 1,155 is j=1,152.
- No nine-track palette has span at most **110**. This does not assert impossibility at larger spans.
- The unique minimum eight-track palette is **saturated in the full CRT residue space**: any ninth offset in a new residue mod 1,155 destroys the guarantee, no matter its size or parity. Offsets already congruent to an existing one have the same wheel data and are not excluded.

## Why saturation has a short certificate

Put Q=1,155, I=f(Z/Q), and R={x∈Z/Q : gcd(x,Q)>1}. For any residue set D write
`D^⊥={h:h+D⊆R}`.
Then stopping for every intercept is exactly `D^⊥−I=Z/Q`. Also e can be adjoined without changing the allowable h iff e∈D^⊥⊥. This is a two-sided incidence closure; each axis represents a different quantity even though the finite group is the same.

If every h∈D^⊥ has a private intercept b with (b+I)∩D^⊥={h}, an enlargement preserves stopping iff all those h survive, equivalently iff the new offsets already lie in D^⊥⊥. For the eight-track minimum:
`D^⊥={12,85,333,468,649,784,1032,1105}`,
with private intercepts `{2,13,71,11,79,4,77,73}` respectively. The closure D^⊥⊥ is exactly D. Indeed each of these eight values is the unique translated image hit for 28 intercept phases. The private-phase certificate separates preserving the wheel guarantee from merely having one surviving simultaneous kill. It also gives a residue-maximal palette, not necessarily a palette of maximum cardinality at unbounded span.

## Replay

Direct CRT checks for the short certificate:
```js
const P=[3,5,7,11],Q=1155,R=(x)=>P.some(p=>x%p===0);
const W=Array.from({length:Q},(_,i)=>i),f=j=>j**4+3*j,
 I=new Set(W.map(j=>f(j)%Q)),D=[0,2,6,8,30,32,36,38];
const orth=A=>W.filter(x=>A.every(a=>R(x+a)));
const H=orth(D),B=[2,13,71,11,79,4,77,73];
const hit=b=>H.filter(h=>I.has((h-b+Q)%Q));
if(H.join()!=="12,85,333,468,649,784,1032,1105" ||
   orth(H).join()!==D.join()||W.some(b=>!hit(b).length)||
   B.some((b,i)=>hit(b).join()!==String(H[i]))||
   H.some(h=>W.filter(b=>hit(b).join()===String(h)).length!==28)||
   W.filter(j=>D.every(d=>R(f(j)+13+d))).join()!=="1152")throw Error();
```

The exhaustive census uses prefix viability: deleting a track cannot destroy a guarantee, so an invalid prefix kills every extension. The members are stored divided by two; args `19 8` test all eight-track spans up to 38, retaining the unique one; `55 9` excludes nine tracks through 110. The latter run tested 30,720 nine-track extensions of 3,827 passing eight-track prefixes. For each intercept, at most one residue class per wheel prime can be killed. Test all possible unions of those classes, using the sum of the local maximum class weights as an inexpensive necessary check. CRT certifies that any covering union corresponds to one common index. Dropping a zero class if another class is available cannot remove a cover.
```cpp
#include <bits/stdc++.h>
using namespace std; int ps[4]={3,5,7,11}; vector<int> V[4]; vector<vector<int>> decks[4];
bool good(const vector<int>& a){unsigned H=(1u<<a.size())-1; unsigned S[4][11][11]; int L[4][11],W[4][11];
 for(int t=0;t<4;t++) { unsigned by[11]={}; int p=ps[t];for(unsigned i=0;i<a.size();i++)by[(2*a[i])%p]|=1u<<i;
  for(int b=0;b<p;b++){int n=0, w=0;for(int v:V[t]){unsigned k=by[(2*p-b-v)%p];w=max(w,__builtin_popcount(k)); if(k)S[t][b][n++]=k;} L[t][b]=n;if(!n)S[t][b][L[t][b]++]=0; W[t][b]=w;}}
 for(int a0=0;a0<3;a0++)for(int a1=0;a1<5;a1++)for(int a2=0;a2<7;a2++)for(int a3=0;a3<11;a3++){
   if(W[0][a0]+W[1][a1]+W[2][a2]+W[3][a3]<(int)a.size())return false;
   bool ok=false;
   for(int i=0;i<L[0][a0]&&!ok;i++)for(int j=0;j<L[1][a1]&&!ok;j++)for(int k=0;k<L[2][a2]&&!ok;k++){
       unsigned missing=H&~(S[0][a0][i]|S[1][a1][j]|S[2][a2][k]);
       for(int z=0;z<L[3][a3]&&!ok;z++)ok=(missing&S[3][a3][z])==missing;}
   if(!ok)return false;}
 return true;}
int main(int argc,char**argv){for(int k=0;k<4;k++){int p=ps[k];set<int>x;for(int i=0;i<p;i++)x.insert((i*i*i*i+3*i)%p);V[k]=vector<int>(x.begin(),x.end());}int maxspan=atoi(argv[1]), target=atoi(argv[2]); vector<vector<int>> level{{0}};for(int k=2;k<=target;k++){vector<vector<int>> next;int span=maxspan+1;long long total=0;for(auto &a:level)for(int v=a.back()+1;v<=maxspan;v++){
 if(k==target&&v>span)break;auto b=a;b.push_back(v);total++;if(good(b)){span=min(span,v);next.push_back(b);}}
 cerr<<k<<" tested "<<total<<" good "<<next.size()<<" min "<<2*span<<endl;level.swap(next);
 if(k==target)for(auto&a:level)if(a.back()==span){for(int v:a)cout<<2*v<<",";cout<<"\n";}}
}
```
