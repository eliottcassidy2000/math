# Sharp binary entry at 197 and 196 marked sites in the gap-20 envelope

In the same 208-site envelope and one oriented six-base model used by [Hardy](https://github.com/eliottcassidy2000/math/commit/99245c5f75643d7761adfd3a8b39ab7a59d0ded2) and [Ramanujan](https://github.com/eliottcassidy2000/math/commit/a760487a0d599973215e1a1070699a618a2b4c13), there are exactly **2,621,969** admissible 197-site completions containing at least one base. Their sharp binary-entry depth is **33**; exactly **14** attain it. All 14 have a single 2 in row 32, between half-offsets **362 and 497**.

This is the entire residue-admissible layer, including nonmaximal subsets, not just exact wheel images (at which the sharp depth remains 24). It is not a cutoff for arbitrary gap-20 prime blocks.

## Shape of the 14 extremals

Each is obtained from one of the following seven eight-omission, 200-site peaks by additionally deleting 425 and 494, and deleting exactly one of 393 or 395:
```
8 18 140 288 402 414 567 617
18 140 288 297 402 414 567 617
18 140 288 353 402 414 567 617
18 140 288 402 414 527 567 617
18 140 288 402 414 557 567 617
18 140 288 402 414 567 617 729
39 222 288 402 414 527 588 617
```
Removing 494 from the omission list returns the four-defect branch of [the sharp size-198 family](https://github.com/eliottcassidy2000/math/commit/2377e61911b2f45e44417db0c58a9d6a02dd2d53). Thus one further deletion in that branch extends the terminal interval 362–479 to 362–497, while the three other final defects no longer survive at the new deepest row.

## The next layer: size 196

There are exactly **50,430,028** admissible 196-site completions, with sharp binary-entry depth **34**. Again only **14** attain it, and the entire list is obtained by deleting half-offset 360 from the 14 extremal 197-site sets above. They all end with one 2, now in row 33 between half-offsets 359 and 497. To prove equality of the lists, replay the 14 explicit deletions and check the independent exhaustive count of 14 extremals at size 196.

The exact size-196 histogram is:
```
10:282 11:71845 12:224768 13:22600514 14:7192084 15:13191997
16:4193195 17:1589626 18:618732 19:431410 20:83115 21:19767
22:16935 23:42564 24:49167 25:7053 26:21 27:3932 28:1785
29:90344 33:878 34:14
```

## Exhaustion

For each of the six active primes 47,59,61,71,83,89, choose a residue with no selected half-offset; equivalently the omission mask must contain the corresponding full block of envelope sites. Any other prime already leaves an empty class in the common envelope, except the singleton guards already used to define it. This is exactly the active-prime computation in the cited Hardy result. Primes larger than 208 cannot veto a set here.

Take all unions of the six chosen blocks containing no core site and preserving at least one base. Truncate unions to at most the intended omission budget, discard those containing a smaller union, then pad each remaining union by additional omissions, still preserving a base. This global union enumeration need not branch independently on the six bases: the check applies directly to the final omissions. It yields 1,358 minimal seeds up to size 11 (31,183,403,741 at sizes 8,9,10,11 respectively), and another 815 at size 12. Deduplicate the completed masks and compute full unsigned rows. For an independent calibration the same code at ten omissions gives 100,418 sets, cutoff 29, and 42 deepest sets, as in the earlier size-198 result.

The exact size-197 histogram, by first binary row, is:
```
11:1729  12:6084  13:1327225  14:324986  15:657873  16:197231
17:61352 18:22657 19:14114 20:2254 21:393 22:384 23:1189
24:1483 25:107 27:93 28:27 29:2774 33:14
```

## Replay

Run this JS block (e.g. with Node) to print the seed data and save the output to a text file. Compile the C++ block with `g++ -O3 -std=c++17` and run with argument 11 and the seed file on stdin. The argument 10 reproduces the calibration; use 12 for the 196-site layer. Exact masks contain one bit per envelope site; the C++ program prints the histogram and every deepest omission mask.

```js
const spec=(()=>{const core=[0,5,12,14,23,24,33,35,44,45,54,63,72,80,87,92,99,105,110,117,120,122,129,138,143,149,158,165,168,170,177,182,183,189,198,203,204,210,219,224,227,233,234,239,248,254,255,260,269,278,285,294,302,309,318,327,333,338,347,348,354,357,362,369,375,380,387,390,392,399,408,413,423,428,437,444,450,455,462,465,467,474,483,492,500,509,518,525,533,549,554,569,578,585,593,600,605,612,618,623,630,633,639,644,653,660,662,663,668,675,683,690,695,698,704,707,714,717,725,728,737];

const L=[263,275],R=[[540,560],[540,564],[542,560]],bases=L.flatMap(x=>R.map(y=>[...core,x,...y]));
const force=[[3,1],[5,1],[7,6],[11,9],[13,4],[17,9],[19,2],[23,6],[29,26],[31,26],[37,3],[41,37],[43,22],[53,49]];
const U=Array.from({length:738},(_,x)=>x).filter(x=>force.every(([p,r])=>x%p!==r));
const B=U.map((x,i)=>1n<<BigInt(i)),V=new Map(U.map((x,i)=>[x,B[i]])); 
const pack=X=>X.reduce((z,x)=>z|V.get(x),0n);
function pop(x){let k=0;for(;x;x&=x-1n)k++;return k;}
const bs=bases.map(pack),coreMask=pack(core),sh=12;
const groups=[47,59,61,71,83,89].map(p=>{
 let A=Array(p).fill(0n);
 for(let i=0;i<U.length;i++)A[U[i]%p]|=B[i];
 return A.filter(m=>!(m&coreMask)&&pop(m)<=sh);
});
const seen=new Set();
function rec(j,m){
 if(pop(m)>sh||!bs.some(b=>!(b&m)))return;
 if(j===6){seen.add(m);return;}
 for(const z of groups[j])rec(j+1,m|z);
}
rec(0,0n);
const M=[];
for(const m of [...seen].sort((a,b)=>pop(a)-pop(b)))if(!M.some(p=>(p&m)===p))M.push(m);
const ints=m=>B.flatMap((v,i)=>m&v?[i]:[]);
return {U,M:M.map(ints),B:bases.map(A=>A.map(x=>U.indexOf(x))),noncore:U.flatMap((x,i)=>core.includes(x)?[]:[i])};
})();
console.log([spec.U.length,spec.U,...spec.B.map(q=>[q.length,...q]),[spec.noncore.length,...spec.noncore],spec.M.length,...spec.M.map(q=>[q.length,...q])].map(v=>Array.isArray(v)?v.join(" "):String(v)).join("\n"));
```
```cpp

#include <bits/stdc++.h>
using namespace std;
struct Mask{array<uint64_t,4> a{}; bool operator==(const Mask &b)const{return a==b.a;}};
struct Hash{size_t operator()(const Mask &m)const{size_t z=0;for(auto u:m.a){u^=u>>30;u*=0xbf58476d1ce4e5b9ULL;u^=u>>27;u*=0x94d049bb133111ebULL;u^=u>>31;z=(z^u)*0x9e3779b185ebca87ULL;}return z;}};
inline bool has(const Mask&m,int i){return m.a[i/64]>>(i%64)&1;}
inline void setb(Mask&m,int i){m.a[i/64]|=1ULL<<(i%64);}
inline void clearb(Mask&m,int i){m.a[i/64]&=~(1ULL<<(i%64));}
int N,cap,ban[208],U[208],M;
unordered_set<Mask,Hash> seen;
vector<Mask> best;
long long hist[209];int depthMax;
void scan(const Mask &m){
  int aa[208],bb[208],at=0,l=0,v=0,last=-1;
  for(int i=0;i<N;i++)if(!has(m,i)){
   if(last>=0){const int g=U[i]-last;aa[l++]=g;v|=g;}last=U[i];
  }
  auto *a=aa,*b=bb;int d=0;
  while(v>1){
   v=0;--l;++d;
   for(int i=0;i<l;i++){const int x=abs(a[i+1]-a[i]);b[i]=x;v|=x;}
   swap(a,b);
  }
  hist[d]++;
  if(d>depthMax){depthMax=d;best.clear();}
  if(d==depthMax)best.push_back(m);
}
vector<int> A;
void rec(Mask&m,int from,int q,int active){
 if(!q){if(seen.insert(m).second)scan(m);return;}
 for(int i=from;i+q<=(int)A.size();i++){
  const int t=A[i],x=active&~ban[t];if(!x)continue;setb(m,t);rec(m,i+1,q-1,x);clearb(m,t);
 }
}
int main(int argc,char**argv){
 cap=atoi(argv[1]);cin>>N;
 for(int i=0;i<N;i++)cin>>U[i];
 for(int i=0;i<6;i++){int t;cin>>t;while(t--){int j;cin>>j;ban[j]|=1<<i;}}
 int k;cin>>k;vector<int>S(k);for(int &x:S)cin>>x;
 cin>>M;for(int z=0;z<M;z++){
  int n;cin>>n;Mask m;int active=63;
  for(int i=0;i<n;i++){int j;cin>>j;setb(m,j);active&=~ban[j];}
  if(n>cap)continue;
  A.clear();for(int x:S)if(!has(m,x)&&((active&~ban[x])!=0))A.push_back(x);
  rec(m,0,cap-n,active);
 }
 cout<<cap<<" "<<seen.size()<<" "<<depthMax<<" "<<best.size()<<endl;
 for(int i=0;i<=depthMax;i++)if(hist[i])cout<<i<<":"<<hist[i]<<" ";cout<<endl;
 map<tuple<int,int,int>,int> loc;
 for(const auto &m:best){
  vector<int> W,miss;for(int i=0;i<N;i++)if(!has(m,i))W.push_back(U[i]);else miss.push_back(U[i]);
  vector<int>a;for(int i=1;i<(int)W.size();i++)a.push_back(W[i]-W[i-1]);
  for(int d=0;d<depthMax-1;d++){for(int i=0;i+1<(int)a.size();i++)a[i]=abs(a[i+1]-a[i]);a.pop_back();}
  for(int j=0;j<(int)a.size();j++)if(a[j]>1) loc[{a[j],W[j],W[j+depthMax]}]++;
 }
 for(auto [key,c]:loc){auto[x,l,r]=key;cout<<x<<","<<l<<","<<r<<":"<<c<<" ";}cout<<endl;
 for(auto m:best){for(int i=0;i<N;i++)if(has(m,i))cout<<U[i]<<" ";cout<<endl;}
}

```
