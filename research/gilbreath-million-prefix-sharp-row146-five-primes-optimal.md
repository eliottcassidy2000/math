# Five primes suffice at the sharp million-gap deadline, and five are necessary

The earlier [ten-test sharp million-gap certificate](https://github.com/eliottcassidy2000/math/blob/2ddf7769d826727723f33d35572092b5dfd0c89b/research/shannon-gilbreath-million-prefix-sharp-146-one-prime-augmentation.md) adds a test to an inherited nine-prime panel. Re-optimize the panel for **binary cooling at row 146** rather than demanding that the old 262,144-gap exact seed still be forced at row 110. On the 1,048,576-gap prefix, **{3,5,13,43,193}** suffice with zero exact gap reads, no interior checkpoint, and no terminal prime supplied. Use only the standard four-wide gap bands and parities, and starting prime 3.

This panel is optimal in **both** cardinality and largest test prime under these observations. Four tests cannot suffice even if arbitrarily large primes are allowed, and no panel capped below 193 can suffice regardless of size. Row 146 is sharp even for the actual tape. The apparent extra cost of carrying old tests was the stronger old observation target, not an obligatory tax at the new deadline.

## Five named obstructions with disjoint rejection lists

Each listed alternative differs from the actual tape only at adjacent raw indices i and i+1. The change at i is δ and at i+1 is −δ; both stay within their supplied coarse bands and parities. Their only changed intermediate prime position is shifted by 2δ. All other candidate positions are unchanged actual primes, so factoring that one changed (composite) integer gives the **complete** rejection list across all possible prime tests.

| zero-based i | actual pair | δ | all rejecting primes | a row-146 cell and its actual/false heights |
|---:|---|---:|---|---|
| 733596 | (12,21) | +2 | {193,57587} | 733582: 0 / 2 |
| 733583 | (6,3) | −2 | {43,131,1973} | 733578: 0 / 2 |
| 733588 | (4,6) | +2 | {5,29,76649} | 733560: 0 / 2 |
| 733594 | (7,30) | +2 | {13,311,2749} | 733568: 1 / 3 |
| 733598 | (9,3) | −2 | {3,101,12227} | 733582: 0 / 2 |

The alternatives also preserve the true endpoint, although that endpoint is not needed for the upper bound. The five lists are pairwise disjoint. Any successful panel hits all five, and the first list alone requires a prime at least 193. The verifier below independently replays each short backward cone and derives the lists from integer factorization. It also checks the actual tape is nonbinary at 145 and binary at 146.

## Sufficiency on all linked paths, not just on these swaps

The prefix-position graph uses the five moduli. Prune by reachability from the root and backward from all feasible terminal positions. Singleton graph layers factor the compatible tapes into independent finite path-choice blocks. Represent each integer array entry as a reduced decision diagram on those named block choices. Absolute difference is computed pointwise, with both parents always receiving the same choice of any shared variable. Equal outputs are contracted; only nodes unreachable from the current row are collected. This is the exact symbolic fold, not a box hull and not a cutoff on the number of simultaneous edits.

Verified run: 110,208 ambiguity blocks, 304,552 nonconstant raw positions, 583 and 1,157 still nonconstant in the two halves at row 80, six at row 140, and zero at row 146. The exact leading maximum is at most one at every row up to 146, and the common row there is binary. The fixture's terminal prime is **16,290,089**. The graph itself infers a singleton terminal; it was not supplied to the checker.

The mechanism is the finite staircase version of keeping the marked observable rather than reconstructing the underlying tape. The earlier row-110 constraint detects small old defects that the row-146 target is allowed to forget; the five disjoint witnesses instead all sit near the late right-hand renewal obstruction. There is still no claim of an infinite renewal or a proof of Gilbreath's conjecture.

## Exactly two panels attain both minima

Restrict the five disjoint rejection lists to primes at most 193. A five-test panel must pick exactly one prime from each of {193}, {43,131}, {5,29}, {13}, {3,101}. Two more allowed edits force the last two nontrivial choices:

- At (733593,733594), change the two half-gaps by (−2,+2). The complete rejection list is {5,109,20393}, and cell 733568 changes 1 → 3. Only 5 is in the five mandatory slots.
- At (983008,983011), change the two half-gaps by (−2,+2). The complete rejection list is {3,7,233,21751,723997}, and cell 982867 changes 0 → 4. Only 3 is in the mandatory slots. This witness shifts three interior prime positions, not just one.

Thus the only possible joint optima are {3,5,13,193} plus either 43 or 131. Both pass the same exhaustive symbolic replay. With 131 the graph has 111,882 ambiguity blocks and the fold makes 34,150,469 memoized nontrivial calls, with six hot cells at row 140 and none at 146. This classifies panels attaining the two minima together, not all five-prime panels without a ceiling.

## Replays

Compile the C++ checker with `-O3 -std=c++17` and run `./seed 1048576 146 3 5 13 43 193`. The checker prints the exact max height of the current symbolic row and the count of live cells, with separate statistics for the two halves and the join. The prime sieve is only a source of the input color record.

```cpp
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <numeric>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
using namespace std;
using B=uint8_t;
struct Block {int l,h;vector<vector<B>> paths;};
struct Node {int var; vector<int> ch; int maxheight;};
struct Hash {size_t operator()(const vector<int>& a)const{size_t v=0x9e3779b97f4a7c15ULL;for(int x:a)v^=size_t(x+13)+0x9e3779b97f4a7c15ULL+(v<<6)+(v>>2);return v;}};
struct DD {
 vector<Node> nodes;unordered_map<vector<int>,int,Hash> uni;
 unordered_map<uint64_t,int> memo;const vector<int> *arity;long long ops=0;
 DD(const vector<int>& x):arity(&x){for(int i=0;i<256;i++)nodes.push_back({-1,{},i});}
 int mk(int v,vector<int> c){
  if(all_of(c.begin(),c.end(),[&](int i){return c[0]==i;}))return c[0];
  vector<int> k;k.reserve(c.size()+1);k.push_back(v);k.insert(k.end(),c.begin(),c.end());auto it=uni.find(k);if(it!=uni.end())return it->second;
  int n=nodes.size(),m=0;for(int x:c)m=max(m,nodes[x].maxheight);nodes.push_back({v,move(c),m});uni.emplace(move(k),n);return n;
 }
 int dif(int x,int y){
  if(x==y)return 0;if(x<256&&y<256)return abs(x-y);if(x>y)swap(x,y);
  uint64_t k=(uint64_t(x)<<32)|y;auto it=memo.find(k);if(it!=memo.end())return it->second;
  int vx=nodes[x].var,vy=nodes[y].var,v=vx<0?vy:vy<0?vx:min(vx,vy);
  vector<int> z;z.reserve((*arity)[v]);for(int a=0;a<(*arity)[v];a++){int u=(vx==v?nodes[x].ch[a]:x),w=(vy==v?nodes[y].ch[a]:y);z.push_back(dif(u,w));}
  int j=mk(v,move(z));memo.emplace(k,j);ops++;return j;
 }
 void compact(vector<int>& a,int n){
  vector<Node> old=move(nodes);vector<int> m(old.size(),-1);nodes.clear();for(int i=0;i<256;i++)nodes.push_back({-1,{},i});uni.clear();memo.clear();
  function<int(int)> visit=[&](int x){if(x<256)return x;if(m[x]>=0)return m[x];vector<int> c;for(int y:old[x].ch)c.push_back(visit(y));return m[x]=mk(old[x].var,move(c));};
  for(int i=0;i<n;i++)a[i]=visit(a[i]);
 }
};
int main(int argc,char** argv){
 int N=argc>1?stoi(argv[1]):524288,D=argc>2?stoi(argv[2]):230;vector<int> Q;for(int i=3;i<argc;i++)Q.push_back(stoi(argv[i]));if(Q.empty())Q={3,5,13,43,47,67,761,1223,1409};
 int I=ceil(2.0*N*log(2.0*N));vector<B> comp(I);vector<int>P;
 for(int i=2;i<I&&(int)P.size()<N+2;i++)if(!comp[i]){P.push_back(i);if(1LL*i*i<I)for(int j=i*i;j<I;j+=i)comp[j]=1;}
 assert(int(P.size())==N+2);
 vector<B>lo(N),hi(N);int top=3;
 for(int i=0;i<N;i++){int x=(P[i+2]-P[i+1])/2,l=x<3?x:3+4*((x-3)/4)+((x-3)&1);lo[i]=l;hi[i]=l+2*(x>=3);top+=2*hi[i];}
 vector<B>sieve(top+1,1);for(int p:Q)for(int j=2*p;j<=top;j+=p)sieve[j]=0;
 vector<vector<int>>L(N+1);vector<int>pos(N+1,3);L[0].push_back(0);
 for(int i=0;i<N;i++){pos[i+1]=pos[i]+2*lo[i];auto &o=L[i+1];for(int k:L[i]){
  if((o.empty()||o.back()!=k)&&sieve[pos[i+1]+4*k])o.push_back(k);
  if(hi[i]!=lo[i]&&sieve[pos[i+1]+4*(k+1)])o.push_back(k+1);
 }assert(!o.empty());}
 vector<B>canonical=lo;
 for(int i=N-1;i>=0;i--){vector<int>Z;bool a=false,b=false;for(int k:L[i]){
  bool U=binary_search(L[i+1].begin(),L[i+1].end(),k), V=hi[i]>lo[i]&&binary_search(L[i+1].begin(),L[i+1].end(),k+1);
  if(U||V)Z.push_back(k);a|=U;b|=V;}L[i].swap(Z);if(!a&&b)canonical[i]=hi[i];}
 vector<Block>blocks;
 for(int i=1,j=0;i<=N;i++)if(L[i].size()==1||i==N){if(i-j>1||L[i].size()!=1){
 Block b{j,i,{}};vector<B>w(i-j);
 function<void(int,int)>walk=[&](int k,int x){if(k==i){b.paths.push_back(w);if(b.paths.size()>100000)abort();return;}
 if(binary_search(L[k+1].begin(),L[k+1].end(),x)){w[k-j]=lo[k];walk(k+1,x);}
 if(hi[k]>lo[k]&&binary_search(L[k+1].begin(),L[k+1].end(),x+1)){w[k-j]=hi[k];walk(k+1,x+1);}};
 walk(j,L[j][0]);if(b.paths.size()>1)blocks.push_back(move(b));
 }j=i;}
 vector<int>arity;for(auto& b:blocks)arity.push_back(b.paths.size()); DD g(arity);
 vector<int>a(canonical.begin(),canonical.end()),b(N);
 for(int v=0;v<(int)blocks.size();v++){auto &u=blocks[v];for(int i=u.l;i<u.h;i++){vector<int> z;for(const auto&p:u.paths)z.push_back(p[i-u.l]);a[i]=g.mk(v,move(z));}}
 cout<<"N "<<N<<" trueLast "<<P.back()<<" terminalCount "<<L[N].size()<<" blocks "<<blocks.size()<<" panel";for(int p:Q)cout<<" "<<p;cout<<endl;
 for(int t=0;t<=D;t++){
  int l=N-t, w=g.nodes[a[0]].maxheight,m=0,c[3]={0,0,0},bad[3]={0,0,0};assert(w<=1);int mid=N/2;
  for(int i=0;i<l;i++){int z=g.nodes[a[i]].maxheight,s=i+t<mid?0:i>=mid?2:1;m=max(m,z);if(a[i]>=256)c[s]++;if(z>1)bad[s]++;}
  if(t%20==0||m<2||t==D)cout<<t<<" max "<<m<<" non "<<c[0]<<","<<c[1]<<","<<c[2]<<" hot "<<bad[0]<<","<<bad[1]<<","<<bad[2]<<" memoops "<<g.ops<<endl;
  if(m<2)return 0;
  if(t%3==0&&g.nodes.size()>500000)g.compact(a,l);
  g.memo.clear();for(int i=0;i+1<l;i++)b[i]=g.dif(a[i],a[i+1]);a.swap(b);
 }
}
```

Independent lower-bound witnesses:

```js
console.log((()=>{const N=1048576,D=146,M=16300000,spf=new Uint16Array(M),P=[];for(let p=2;p*p<M;p++)if(!spf[p])for(let j=p*p;j<M;j+=p)if(!spf[j])spf[j]=p;for(let p=2;p<M&&P.length<N+2;p++)if(!spf[p])P.push(p);if(P.at(-1)!==16290089)throw Error("sieve");
const top=Uint16Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2),R=[top];for(let t=1;t<=D;t++){let a=R[t-1],b=new Uint16Array(a.length-1);for(let i=0;i<b.length;i++)b[i]=Math.abs(a[i+1]-a[i]);R.push(b);}
function factors(v){if(!spf[v])return[];let r=[];while(spf[v]){let z=spf[v];r.push(z);do{v/=z;}while(v%z===0);}if(v>1)r.push(v);return r;}
function lo(x){return x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1);}
function verify(i,j){let a=Math.max(0,i-D),b=Math.min(N-1,j+D),t=Array.from(top.slice(a,b+1)),del=top[i]===lo(top[i])?2:-2;t[i-a]+=del;t[j-a]-=del;
 for(let k of [i,j]){if(lo(top[k])!==lo(t[k-a])||((top[k]^t[k-a])&1)||t[k-a]<1)throw Error("band");}
 let C=new Set();for(let k=i;k<j;k++)for(let p of factors(P[k+2]+2*del))C.add(p);
 for(let r=0;r<D;r++)t=t.slice(1).map((x,z)=>Math.abs(x-t[z]));
 let w=[];for(let k=0;k<t.length;k++)if(t[k]!==R[D][a+k])w.push([a+k,R[D][a+k],t[k]]);
 if(!w.length)throw Error("not false");return {i,j,x:[top[i],top[j]],delta:del,F:[...C].sort((a,b)=>a-b),w:w[0]};}
if(R[D-1].every(x=>x<=1)||R[D].some(x=>x>1))throw Error('actual deadline'); const pack1=[[733596,733597],[733583,733584],[733588,733589],[733594,733595],[733598,733599]];
function check(pack){const Q=new Set(),out=[];for(const [i,j] of pack){const s=verify(i,j);if(!s.F.length||s.F.some(p=>Q.has(p))||s.w[2]<=1)throw Error("packing");for(let p of s.F)Q.add(p);out.push(s);}return out;}
return {disjoint:check(pack1), extra:[verify(733593,733594),verify(983008,983011)]};})());
```
