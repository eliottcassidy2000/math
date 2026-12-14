# The full physical four-center, cap-two Catalan loss table

For four centers and page cap two, with even large-shore widths b=2u, c=2v deep in the central chamber, write W=u+v mod 5. The exact physical losses are
```
W      0     1     2      3      4
ell    0     8/5   11/5   14/5   12/5
```
[Cauchy's two entries and lower bounds](https://github.com/eliottcassidy2000/math/commit/46c7266e5138c3953a40cbbbd7270ac01febd560) give 0, 8/5, 12/5 and lower bounds 11/5, 9/5 for the two missing entries. Below are physical witnesses for both missing entries and a finite exact exclusion of 9/5 at residue three. This is a local chart table, not a proof of unrestricted #600.

## Two certificates as actual simple graphs

Encode a center type by a four-bit mask. For every size-two or size-three type, start with 20 large-shore vertices of that type in each shore; change only the counts listed below. Other types are absent. A non-tight edge entry (x,y,n) means n edges from left type x to right type y. A missing entry (side,type,center_bit,n) leaves one unused page at that marked center in each of n copies of the type. Use a new endpoint for every listed non-tight incidence or missing-page marker. Then fill each tight type pair independently to its residual degree list, with degree 2 except for these specified deletions. All opposite degree sums balance. With at least two good vertices on each side, Gale–Ryser gives simple edges for each pair, or use the explicit replay below. Non-tight and tight pairs are disjoint as type pairs, and every center spoke has either one or two pages. Each cross edge has either one or two pages. Thus these are actual finite graphs, not just feasible aggregate integer signatures.

* W=2: left count changes 13:-1,14:-1. Right changes 3:-1,5:-1,6:-1,9:-1,10:-1,11:+1. Non-tight edges (7,11,2); missing entries (L,11,1,2), (L,11,2,2), (R,11,8,2). This gives (b,c)=(198,196) and 1889 edges, loss 22/10.
* W=3: left changes 9:-1,14:-1. Right changes 3:-1,5:-1,6:-1,7:+1. Non-tight edges (11,7,2), (12,9,1), (13,7,2); missing entries (R,9,8,1), (R,11,8,1), (R,14,8,2). This gives (198,198) and 1898 edges, loss 28/10.

Add arbitrarily large tight orientation blocks to these witnesses to preserve loss in the same lattice class. For even widths the [Catalan period lattice](https://github.com/eliottcassidy2000/math/commit/60e90267072410b1916258a46d1659991e5975db) makes W the full normalized class. Combined with the earlier lower bound, the first witness determines ell(2).

## Excluding 9/5 at residue three

Use tenths as units. Since loss differs from 24(b+c)/5 by an integer, the only candidate between the known lower bound 18 and the physical witness 28, strictly below the witness, is 18. At that budget an isolate (48) and a size-one type are impossible. For a size-one type its cheapest cross edge costs at least 10; two cross edges already spend 20, and one leaves an unused page of cost 19.

A size-four vertex can therefore only meet size-two types and each such cross edge costs 6 (overlap two). Two cross edges are necessary to cover its four spokes; then it has four missing pages of cost 1 each. Three cross edges cost 18 and still leave two required page deficits. With two cross edges, the two size-two endpoint sets have to be disjoint. Thus a size-four vertex uses 16 units, and at total cost 18 only one further atom can occur: a size-three/size-three overlap-two edge of cost 2. However the two disjoint size-two endpoint types have four odd losses of tight demand at their four marked spokes. They affect four distinct tight type pairs, all in one orientation. The one additional edge can change parities of only two demands in that orientation (the other two go to the other orientation). It cannot make all four pairwise differences even, as required by 2(n_X−n_Y)=D_X−D_Y. So size four is impossible too.

For the remaining types enumerate **all** multisets of cost 18 of the following atoms: unused page at size two (7) or size three (3); size-two/size-two edge of overlap one (4) or two (18); size-three/size-three overlap two (2); and size-two/size-three overlap two (10). Each edge sends a deficit into both incident ports for each common center. At every tight pair reject odd difference of endpoint deficits; then integrate the exact difference equations on both orientation graphs, rejecting inconsistent cycles. The free common offset in either graph shifts (b,c) by (6,4) or (4,6), so it cannot change the output signature (b mod 2,c mod 2,(b+c) mod 5).

The replay visits 39,645,562 multisets (114 atoms), 26,456 passing the parity test and 436 passing the cycle test. The only resulting signatures and counts are 011:4, 101:4, 111:428. Required signature 001 never appears. Even solutions of the necessary relaxation would not necessarily lift to physical graphs, but rejecting all of them is enough for this lower bound.

## Consequences for physical support

Here min_nonzero ell=8/5 and max ell=14/5 < 2 min_nonzero ell. Thus every nonzero target in a scalar decoder with at least one nonzero column admits a one-port assignment whose cost is below the cost of any two used ports: prime modulus five makes the column surjective. **Every** optimum for a nonzero target uses exactly one port; this holds on the [protected physical realization](https://github.com/eliottcassidy2000/math/commit/4ed017a7c06d7feb13524d86ed8b39b2925edccb), not merely for the trial using two copies of the cheapest label. At target zero no port is needed. The [mixed theta kernel](https://github.com/eliottcassidy2000/math/commit/cd75ee531551d5eda4fd531eb700b904d7c0ae54) also always takes its one-jump option for this particular table. Different k or K may have different spectra.

## Replays

The first integer-only C++ program makes the exclusion check. The second constructs the two simple graphs and counts every edge and page from scratch.

```cpp
#include <bits/stdc++.h>
using namespace std;
struct A{int w; uint64_t mask; vector<int> p;};
int main(){
 vector<int> T;for(int m=1;m<16;m++)if(__builtin_popcount(m)==2||__builtin_popcount(m)==3)T.push_back(m);
 auto pop=[](int m){return __builtin_popcount(m);};
 vector<array<int,4>> port(20); vector<vector<pair<int,int>>> adj(20);int P=0;
 for(int i=0;i<10;i++)for(int j=10;j<20;j++){int x=T[i]&T[j-10];if(pop(x)==1&&pop(T[i])+pop(T[j-10])==5){port[i][__builtin_ctz(x)]=P;port[j][__builtin_ctz(x)]=P+1;adj[i].push_back({j,P});adj[j].push_back({i,P+1});P+=2;}}
 vector<A>Aa;
 auto add=[&](int w,vector<int> p){uint64_t m=0;for(int q:p)m^=1ULL<<(q/2);Aa.push_back({w,m,p});};
 for(int i=0;i<10;i++)for(int j=10;j<20;j++){
 int x=T[i]&T[j-10],z=pop(x),w=0,l=pop(T[i]),r=pop(T[j-10]);
 if(z==1&&l==2&&r==2)w=4;
 if(z==2)w=l==r?(l==3?2:18):10;
 if(w){vector<int>p;for(int k=0;k<4;k++)if((x>>k)&1){p.push_back(port[i][k]);p.push_back(port[j][k]);}add(w,p);}
 }
 for(int i=0;i<20;i++)for(int k=0;k<4;k++)if((T[i%10]>>k)&1)add(pop(T[i%10])==2?7:3,{port[i][k]});
 sort(Aa.begin(),Aa.end(),[](auto a,auto b){return a.w<b.w;});
 int D[48]={}; long long n=0,even=0,consistent=0; map<tuple<int,int,int>,long long>B;
 function<void(int,int,uint64_t)> rec=[&](int lo,int left,uint64_t m){
 if(!left){
  n++;if(m)return;even++;
  int s[2]={0,0},V[20];fill_n(V,20,99);
  for(int i=0;i<20;i++)if(V[i]==99){V[i]=0;vector<int>Q{i};
   for(int k=0;k<(int)Q.size();k++){int u=Q[k];s[u/10]+=V[u];for(auto[j,p]:adj[u]){
    int v=V[u]-(D[p]-D[p^1])/2;
    if(V[j]==99){V[j]=v;Q.push_back(j);}else if(V[j]!=v)return;
   }}
  }
  consistent++;B[{s[0]&1,s[1]&1,((s[0]+s[1])%5+5)%5}]++;return;
 }
 if(left==1)return;
 for(int i=lo;i<(int)Aa.size()&&Aa[i].w<=left;i++){
  if(left-Aa[i].w==1)continue;
  for(int p:Aa[i].p)D[p]++;rec(i,left-Aa[i].w,m^Aa[i].mask);for(int p:Aa[i].p)D[p]--;
 }
 };
 rec(0,18,0);
 cout<<P<<" "<<Aa.size()<<" "<<n<<" "<<even<<" "<<consistent<<"\n";
 for(auto [k,v]:B){auto[a,b,c]=k;cout<<a<<b<<c<<" "<<v<<"\n";}
}

```

```js
const cases=[
 {W:2,c:22, B:{13:-1,14:-1},C:{3:-1,5:-1,6:-1,9:-1,10:-1,11:1},rel:[[7,11,2]],miss:[[0,11,1,2],[0,11,2,2],[1,11,8,2]]},
 {W:3,c:28, B:{9:-1,14:-1},C:{3:-1,5:-1,6:-1,7:1},rel:[[11,7,2],[12,9,1],[13,7,2]],miss:[[1,9,8,1],[1,11,8,1],[1,14,8,2]]}
];
const pop=x=>x.toString(2).replaceAll('0','').length;
for(const a of cases){
 const T=Array.from({length:16},(_,m)=>m).filter(m=>[2,3].includes(pop(m)));
 const pool=[a.B,a.C].map(v=>Object.fromEntries(T.map(m=>[m,Array.from({length:20+(v[m]??0)},()=>({mask:m,rem:[2,2,2,2],pages:[0,0,0,0],used:false}))])));
 const E=[];
 function take(s,m){const z=pool[s][m].find(z=>!z.used);z.used=true;return z;}
 function link(v,w){E.push([v,w]);for(let j=0;j<4;j++)if((v.mask&w.mask)>>j&1){v.rem[j]--;w.rem[j]--;v.pages[j]++;w.pages[j]++;}}
 for(const [x,y,n] of a.rel)for(let i=0;i<n;i++)link(take(0,x),take(1,y));
 for(const [s,x,q,n] of a.miss)for(let i=0;i<n;i++)take(s,x).rem[Math.log2(q)]--;
 for(const x of T)for(const y of T){const q=x&y;if(pop(q)!==1||pop(x)+pop(y)!==5)continue;
  const j=Math.log2(q),L=pool[0][x].slice(),R=pool[1][y].slice();
  if(L.reduce((s,v)=>s+v.rem[j],0)!==R.reduce((s,v)=>s+v.rem[j],0))throw Error('balance');
  for(const v of L){const r=v.rem[j];R.sort((a,b)=>b.rem[j]-a.rem[j]);for(let i=0;i<r;i++){if(R[i].rem[j]<=0)throw Error("realization");link(v,R[i]);}}
  if(R.some(v=>v.rem[j]))throw Error("unfilled");
 }
 let Z=E.length;const N=pool.map(P=>Object.values(P).flat().length);
 for(const side of pool)for(const L of Object.values(side))for(const v of L)for(let j=0;j<4;j++)if(v.mask>>j&1){Z++;if(v.pages[j]<1||v.pages[j]>2)throw Error("page");}
 const IDs=pool.map(P=>new Map(Object.values(P).flat().map((v,i)=>[v,i])));const es=new Set();
 for(const [v,w] of E){const q=pop(v.mask&w.mask);if(q<1||q>2)throw Error("overlap");es.add(IDs[0].get(v)+":"+IDs[1].get(w));}
 if(es.size!==E.length||N.some(n=>n%2)||((N[0]+N[1])/2)%5!==a.W||48*(N[0]+N[1])-10*Z!==a.c)throw Error([N,Z,a]);
 console.log({W:a.W,N,edges:Z,lossTenths:a.c});
}
```
