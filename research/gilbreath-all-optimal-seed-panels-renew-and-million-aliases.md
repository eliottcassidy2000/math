# Every optimal cutoff panel survives the first doubling

There are [six sharp panels for the original finite row‑110 seed](https://github.com/eliottcassidy2000/math/blob/b507dedaf5305f82eda1779d51599a435561a9fc/research/gilbreath-row110-classify-all-sharp-cutoff-wheel-panels.md). **All six unchanged panels certify the entire 524,288-gap prefix at the same sharp binary row 134**, with safe earlier wall and zero exact magnitude or endpoint reads. The two originally published runs are [Shannon's nine-test fold](https://github.com/eliottcassidy2000/math/blob/72e13fafadbc56af496aebe139267324c7b8b843/research/shannon-gilbreath-same-nine-prime-wheel-doubles-prefix-binary-134.md) and [Euler's lower-ceiling ten-test fold](https://github.com/eliottcassidy2000/math/blob/10474ac17d7e08ca0238a4ad09d7a26a69d475d4/research/euler-gilbreath-ten-prime-1223-wheel-doubles-prefix.md). The four other possibilities now have independent exact replays.

| panel variation | independent blocks at 524,288 | unresolved cells at row 130 | first common binary row |
|---|---:|---:|---:|
| nine with 761 | 52,854 | 2 | 134 |
| nine with 1237 | 52,877 | 2 | 134 |
| ten with {7,17} | 41,710 | 6 | 134 |
| ten with {17,43} | 48,757 | 2 | 134 |
| ten with {43,101} | 51,535 | 2 | 134 |
| ten with {43,1171} | 52,053 | 2 | 134 |

The actual obstruction at row 133 is wholly inside the added half, at columns 515,907 and 515,908. This is not a root-edge or midpoint-splice obstruction.

## Two higher-entropy variants at the next scale

The alternate nine-test panel using 1237 and the ten-test maximum-ambiguity variant using {43,1171} also survive the next doubling to **1,048,576** raw half-gaps. Both reach their first common binary row at **158**, as the original [nine-test](https://github.com/eliottcassidy2000/math/blob/84a84b3705543626cb8f8a0f6fed2fbccd4742ce/research/shannon-gilbreath-streaming-nine-wheel-renewal-million-gaps-158.md) and [ten-test](https://github.com/eliottcassidy2000/math/blob/bf42d28c492c90b8d8c767ca10cce6d4fe56f50a/research/euler-gilbreath-ten-prime-1223-wheel-doubles-prefix.md) variants do. The arithmetic fold uses 29,872,555 and 28,713,612 nonterminal pair applications respectively. This tests two new panels at a million; it is not an assertion about the two other ten-test alternatives at that scale.

For the nine-test variant with 1237, repairing its deadline down to the actual sharp row **146** also costs exactly one additional prime. Its only potentially nonbinary row-146 cells are 733,582, 733,584, 733,586. The six bad diagram leaves reduce to two exact factor lists, of which the inclusion-minimal list is {193,57587}. Thus **193 or 57587** suffices and either is necessary if only one test is added. The choices outside a bad leaf's listed variables can be filled using the actual path, so the rejection sets give necessity as well as sufficiency. This means the two distinct optimal nine-prime certificates share the same finite renewal repair, even though their raw fibers differ.

A useful seam principle explains what can be reused: if the short wheel has a singleton terminal position, every long compatible path has exactly that position at the join. Every short compatible path can then concatenate with every compatible continuation from that position. Moreover any difference cell whose cone ends at or before the join is already certified by the short prefix. Only the new suffix and the depth-wide collar that actually crosses the join require a new computation. This is a deterministic gluing rule, not an assertion that successive prefixes always have such a singleton or binary reset.

## Replays

Use the linked diagram and compaction from Shannon's first doubling for the first table; the five-panel invocation below includes the original ten-test panel as a cross-check.

```js
console.log((()=>{function fixture(N){let S=new Uint8Array(Math.ceil(2*N*Math.log(2*N))),P=[];for(let p=2;p<S.length&&P.length<N+2;p++)if(!S[p]){P.push(p);for(let k=p*p;k<S.length;k+=p)S[k]=1}if(P.length!==N+2)throw Error("sieve");const raw=Uint8Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2),lo=raw.map(x=>x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1)),hi=lo.map(x=>x<3?x:x+2);return {P,raw,lo,hi};}
function addWheel(Q,N,D=256){
 const {P,raw,lo,hi}=fixture(N),M=new Uint8Array(3+2*hi.reduce((a,b)=>a+b,0)+1).fill(1);for(let p of Q)for(let k=2*p;k<M.length;k+=p)M[k]=0;
 let base=3,L=[Int32Array.of(0)],pos=[3];for(let t=0;t<N;t++){base+=2*lo[t];pos.push(base);let u=hi[t]>lo[t],a=[];for(let k of L[t]){if(a.at(-1)!==k&&M[base+4*k])a.push(k);if(u&&M[base+4*(k+1)])a.push(k+1)}L.push(Int32Array.from(a))}
 let live=new Set(L[N]),A=lo.slice(),B=hi.slice();for(let t=N-1;t>=0;t--){let next=new Set,u=hi[t]>lo[t],a=false,b=false;for(let k of L[t]){if(live.has(k)){next.add(k);a=true}if(u&&live.has(k+1)){next.add(k);b=true}}if(u&&(!a||!b)){if(a)B[t]=A[t];else A[t]=B[t]}L[t]=Int32Array.from(next);live=next}
 let blocks=[],last=0,canonical=A.slice();for(let t=1;t<=N;t++)if(L[t].length===1||t===N){if(t-last>1||L[t].length!==1){let opts=[],x=new Uint8Array(t-last);function dfs(i,k){if(opts.length>4096)throw Error('block width');if(i===t){opts.push(x.slice());return}if(L[i+1].includes(k)){x[i-last]=lo[i];dfs(i+1,k)}if(hi[i]>lo[i]&&L[i+1].includes(k+1)){x[i-last]=hi[i];dfs(i+1,k+1)}}dfs(last,L[last][0]);if(opts.length>1){blocks.push({a:last,b:t,opts,pos:pos[last]+4*L[last][0]});canonical.set(opts[0],last)}}last=t}
 if(last!==N)throw Error('terminal multiple');
 let nodes=Array.from({length:256},()=>null),map=new Map();const arity=blocks.map(b=>b.opts.length);
 function node(v,c){if(c.every(x=>x===c[0]))return c[0];let k=v+','+c.join(','),z=map.get(k);if(z!==undefined)return z;z=nodes.length;nodes.push([v,c]);map.set(k,z);if(z>3900000)throw Error('node cap');return z}
 let a=Uint32Array.from(canonical),b=a.slice();
 for(let v=0;v<blocks.length;v++){let {a:i,b:j,opts}=blocks[v];for(let k=i;k<j;k++)a[k]=node(v,opts.map(x=>x[k-i]));}
 let memo=new Map(),pairs=0;
 function apply(x,y){if(x===y)return 0;if(x<256&&y<256)return Math.abs(x-y);if(x>y)[x,y]=[y,x];let key=x*4194304+y,z=memo.get(key);if(z!==undefined)return z;let X=nodes[x],Y=nodes[y],v=Math.min(X?X[0]:Infinity,Y?Y[0]:Infinity),c=Array.from({length:arity[v]},(_,i)=>apply(X&&X[0]===v?X[1][i]:x,Y&&Y[0]===v?Y[1][i]:y));z=node(v,c);memo.set(key,z);pairs++;return z;}
 const maxnode=x=>x<256?x:Math.max(...nodes[x][1].map(maxnode));
 let stats=[],peak=0,full=null,compactions=0;
 function gc(n){const old=nodes,M=new Int32Array(old.length).fill(-1);nodes=Array.from({length:256},()=>null);map=new Map();function visit(x){if(x<256)return x;if(M[x]>=0)return M[x];let [v,c]=old[x];let z=node(v,c.map(visit));M[x]=z;return z}for(let i=0;i<n;i++)a[i]=visit(a[i]);compactions++;}
 for(let t=0;t<=D+2;t++){
 if(maxnode(a[0])>1)throw Error(['wall',t]);let non=0,max=0;for(let i=0;i<N-t;i++){non+=+(a[i]>=256);if(a[i]<256)max=Math.max(max,a[i])}
 if(t%10===0||t>=D){stats.push([t,non,nodes.length,pairs,max]);}
 if(non===0&&max<=1){full=t;break}if(t===D+2)break;if(t%4===0&&nodes.length>500000)gc(N-t);memo=new Map();for(let i=0;i<N-t-1;i++)b[i]=apply(a[i],a[i+1]);[a,b]=[b,a];
 }
 return {Q,N,prime:P.at(-1),blocks:blocks.length,stats,first:blocks[0]?.a,nodes:nodes.length,pairs,full,compactions};
}

const A=[[3,5,13,43,47,67,1223,1237,1409],[3,5,13,43,47,67,761,1223,1409],[3,5,7,13,17,47,67,71,761,1223],[3,5,13,17,43,47,67,71,761,1223],[3,5,13,43,47,67,71,101,761,1223],[3,5,13,43,47,67,71,761,1171,1223]];let out=[];for(const Q of [A[0],...A.slice(2)]){let v=addWheel(Q,524288,160);out.push(v);notify([Q,v.full,v.blocks,v.stats.at(-1)]);}return out;})());
```

The independent C++ fold for the million-size cases, including the bad-leaf factor audit, is below. Compile with `-O3 -std=c++17`. The inputs are N, last desired depth, then the test primes. Run with N=1048576 and depth 158 for the two panels, or depth 146 to print the minimal extra tests. The sieve constructs the measurement fixture; the wheel fold does not read its exact heights or the terminal prime.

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
#include <map>
#include <set>
#include <unordered_set>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
using namespace std;
using B=uint8_t;
struct Block {int l,h,first;vector<vector<B>> paths;};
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
 Block b{j,i,pos[j]+4*L[j][0],{}};vector<B>w(i-j);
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
  if(t==146){
   vector<vector<vector<int>>> fs(blocks.size());
   auto factors=[](int x){vector<int> f;int z=x;for(int p=2;p*p<=z;p++)if(z%p==0){f.push_back(p);do{z/=p;}while(z%p==0);}if(z!=x&&z>1)f.push_back(z);return f;};
   auto prepare=[&](int v){
    auto &r=fs[v];if(!r.empty())return;auto &B=blocks[v];for(const auto &p:B.paths){int w=B.first;vector<int> a;
     for(int i=0;i+1<(int)p.size();i++){w+=2*p[i];auto z=factors(w);a.insert(a.end(),z.begin(),z.end());}
     sort(a.begin(),a.end());a.erase(unique(a.begin(),a.end()),a.end());r.push_back(move(a));}
   };
   set<vector<int>> clauses;vector<int> sofar;int highPaths=0;
   function<void(int)>oblig=[&](int x){if(g.nodes[x].maxheight<=1)return;if(x<256){auto F=sofar;sort(F.begin(),F.end());F.erase(unique(F.begin(),F.end()),F.end());clauses.insert(move(F));highPaths++;return;}
    auto &n=g.nodes[x];prepare(n.var);for(int j=0;j<(int)n.ch.size();j++){int k=sofar.size();auto &f=fs[n.var][j];sofar.insert(sofar.end(),f.begin(),f.end());oblig(n.ch[j]);sofar.resize(k);}
   };
   vector<int> locations;
   for(int i=0;i<l;i++)if(g.nodes[a[i]].maxheight>1){locations.push_back(i);oblig(a[i]);}
   vector<vector<int>> C(clauses.begin(),clauses.end());sort(C.begin(),C.end(),[](auto &a,auto &b){return a.size()<b.size();});
   vector<vector<int>> mini; for(auto &s:C)if(none_of(mini.begin(),mini.end(),[&](auto &t){return includes(s.begin(),s.end(),t.begin(),t.end());}))mini.push_back(s);
   cout<<"hot at146";for(int j:locations)cout<<" "<<j;cout<<" high paths "<<highPaths<<" clauses "<<clauses.size()<<" minimal "<<mini.size()<<endl;
   for(auto &s:mini){cout<<"must hit";for(int p:s)cout<<" "<<p;cout<<endl;}
   vector<int> S;set<vector<int>> answers;
   function<void(vector<vector<int>>,int)>hit=[&](vector<vector<int>> a,int d){if(a.empty()){auto T=S;sort(T.begin(),T.end());answers.insert(T);return;}if(!d||a[0].empty())return;
    for(int p:a[0]){vector<vector<int>> b;for(auto &s:a)if(!binary_search(s.begin(),s.end(),p))b.push_back(s);S.push_back(p);hit(move(b),d-1);S.pop_back();}
   };
   for(int d=0;d<=8&&answers.empty();d++)hit(mini,d);
   for(auto &s:answers){cout<<"optimal extra";for(int p:s)cout<<" "<<p;cout<<endl;}
 }
 if(m<2)return 0;
  if(t%3==0&&g.nodes.size()>500000)g.compact(a,l);
  g.memo.clear();for(int i=0;i+1<l;i++)b[i]=g.dif(a[i],a[i+1]);a.swap(b);
 }
}
```
