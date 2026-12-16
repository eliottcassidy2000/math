# One-bit packet reads have an exact four-cycle penalty

The [direct residue-packet theorem](https://github.com/eliottcassidy2000/math/blob/eace18423e8b6a38f6dcfdd184043a8c1804a742/research/gilbreath-shift-thirty-four-class-robust-residue-packets.md) and [Euler's linear work frontier](https://github.com/eliottcassidy2000/math/blob/272ac59bf1313d5fdf3623c14eb474bdac538a55/research/gilbreath-shift-thirty-four-class-packet-additive-work-budget.md) return the entire residue of each queried modulus. Here each fresh packet returns **one chosen Boolean function** of that residue. After querying a packet it is consumed, whatever predicate was used. Distinct packet supports may overlap, just as in the direct report model; one lie flips one reported bit. No claim applies if overlapping packets reuse cached possibly-corrupt readings. The site is promised to belong to one of the four classes throughout.

| Lies | Erasures | Fixed one-bit reports | Adaptive one-bit reports | Fixed / adaptive whole residues |
|---:|---:|---:|---:|---:|
| 0 | 0 | 2 | 2 | 1 / 1 |
| 0 | 1 | 3 | 3 | 3 / 3 |
| 0 | 2 | 5 | 4 | 4 / 4 |
| 1 | 0 | 5 | 5 | 4 / 4 |
| 1 | 1 | 7 | 6 | 6 / 5 |
| 2 | 0 | 9 | 8 | 8 / 6 |
| 1 | 2 | 11 | 7 | 10 / 7 |

## The fixed lower bound is a literal four-cycle

Use the following valid concrete representatives of the four classes, in prime order 17,23,29,31,37,41:
```
A: 10,14,10,20,29,19
B: 10,14,10,16,33,13
C:  4,14,28, 3,33,13
D: 10, 2,10,20,29,19
```
They exist simultaneously as separate possible sites by CRT; the originally free prime in each class is simply assigned the printed residue. A bit cuts the cycle A–B–C–D–A in at most two edges unless it alternates. An alternating bit has to separate A,D, demanding 23. It also has to separate A,B and B,C. Among possible second primes after 23 only 31 distinguishes *both* those pairs: A,B differ at {31,37,41} and B,C at {17,29,31}. So an alternating bit can occur at most once, at the unique packet 23·31. With k fixed bits the sum of the four cycle-edge Hamming distances is therefore at most 2k+2. A policy tolerating l lies and e located erasures needs all four distances at least d=2l+e+1, so **k≥2d−1**. For d=1 at least two bits are independently necessary for four labels. This establishes the lower bounds for all displayed rows without optimizing a floating relaxation.

Concrete fixed witnesses are verified against *all* marked worlds, not only those four representatives. On the six-prime chart the four classes have respectively one unpinned coordinate (37 or 41), and retaining the two values pinned by others plus one catch-all symbol gives twelve worlds. Masks below specify truth sets over those twelve worlds. The verifier checks that each mask is a Boolean function of the corresponding modulus (constant on every truthful output cell), that packets are not reused, and that all unlike-class vectors have sufficient Hamming distance.

## The adaptive proof keeps the same four-cycle worlds and the full stocks

The twelve-world reduction is exact for minimax: an adversary can fix a canonical catch-all representative for the lower bound, and for the upper bound the predicates deliberately collapse all such values. Enumerate every binary coarsening of a packet's residue partition, up to exchanging the two output labels. The same masks by number of used lies as in the direct-report solver update after a bit. A located erasure leaves worlds alone but removes the used packet and one erasure. For speed an independent safe prune uses a binary sphere bound: erase the next e reports first, choose one surviving world of each possible class at its lowest lie count, and count its `sum binomial(d−e,j)` feasible received strings over the remaining allowed flips. A correct strategy must have disjoint transcript sets for the four chosen representatives. This prune remains valid for a feedback tree because a flip sequence selects a unique received string for a fixed world, and one can pad earlier stopping to the depth bound.

The exact C++ recursion checks both the successful depth and one lower for each row. In particular the stock restriction prevents seven bits from handling two lies, while eight suffice; a lie and two located erasures also need seven, but not eleven as with fixed bits. The result concerns conditional class identification, not endpoint primality.

### Fixed witness replay

```js
const A=[[10,14,10,20,29,null],[10,14,10,16,33,null],[4,14,28,3,null,13],[10,2,10,20,null,19]];
const W=[];
for(let i=0;i<4;i++) {const j=A[i].indexOf(null);for(const x of new Set(A.map(v=>v[j]??"*"))){const u=A[i].slice();u[j]=x;W.push({i,u});}}
const X=A[0].flatMap((_,i)=>[[i],...A[0].slice(i+1).map((_,j)=>[i+j+1,i])]);
const Y=X.map(Q=>{const H={};W.forEach(({u},i)=>{const k=Q.map(q=>u[q]).join(",");H[k]=(H[k]??0)|(1<<i)});return [0,...Object.values(H)];});
const banks=[[[1,63],[3,504]],[[1,63],[3,504],[8,455]],[[1,63],[3,504],[7,63],[8,455],[12,504]],[[1,4032],[4,3448],[7,3584],[8,3640],[9,696],[11,448],[17,504]],[[1,4032],[4,448],[6,3584],[7,4032],[8,3640],[9,952],[13,3576],[16,120],[17,504]],[[1,4032],[4,1400],[6,3584],[7,4032],[8,3640],[9,952],[10,502],[11,448],[13,3576],[16,120],[19,2894]]];
for(let d=1;d<=6;d++){
 const b=banks[d-1];
 if(new Set(b.map(x=>x[0])).size!==b.length||b.some(([j,r])=>Y[j].some(q=>(q&r)!==0&&(q&r)!==q)))throw Error("bad stock");
 for(let a=0;a<W.length;a++)for(let z=a+1;z<W.length;z++)if(W[a].i!==W[z].i&&b.filter(([,r])=>(r>>a&1)!==(r>>z&1)).length<d)throw Error("distance");
}
```

### Adaptive replay

Build with `g++ -O3 bits.cpp -o bits`. Pass `lies erasures reports`; the seven yes inputs and the adjacent no inputs are given by the table. Arrays Y are the exact truth partitions from the fixed replay, in the same order.

```cpp
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;
const vector<vector<int>> Y={{0,448,3647},{0,63,448,3584},{0,3647,448},{0,3591,56,448},{0,519,1080,64,128,256,2048},{0,9,18,3620,448},{0,3584,511},{0,63,448,3584},{0,7,56,448,3584},{0,71,184,256,512,1024,2048},{0,9,466,36,3584},{0,3647,448},{0,3591,56,448},{0,519,1080,64,128,256,2048},{0,9,18,3620,448},{0,448,56,3591},{0,519,56,64,128,256,1024,2048},{0,1,2,3588,8,16,32,448},{0,583,1208,2304},{0,1,66,516,8,144,1056,256,2048},{0,466,3620,9}};const int All=4095;
int classM[4]={7,56,448,3584};int L; vector<int> Cuts[21]; unordered_map<U,bool> mem;long long nodes;int cn[12][4];
using S=array<int,3>;
int united(S const&v){return v[0]|v[1]|v[2];}
bool done(int a){return any_of(classM,classM+4,[a](int c){return !(a&~c);});}
int volume(S const&s,int d,int e){
 if(d<e)return 1<<28;int z=0;for(int c:classM)for(int j=0;j<=L;j++)if(c&s[j]){z+=cn[d-e][L-j];break;} return z;
}
S repl(S const&s,int q){S r{};for(int j=0;j<=L;j++)r[j]=(s[j]&q)|(j?s[j-1]&~q:0);return r;}
struct Step{int sc,j;S l,r;};
bool go(S const &s,int U0,int d,int e){
 nodes++;int a=united(s);if(done(a))return true;if(d<=e||volume(s,d,e)>1<<(d-e))return false;
 U key=U(s[0])|(U(s[1])<<12)|(U(s[2])<<24)|(U(U0)<<36)|(U(d)<<57)|(U(e)<<61);auto f=mem.find(key);if(f!=mem.end())return f->second;
 vector<Step> A;
 for(int j=0;j<21;j++)if(!(U0>>j&1)){
  vector<int> seen;
  for(int q:Cuts[j]){
   q&=a;if(find(seen.begin(),seen.end(),q)!=seen.end())continue;seen.push_back(q);
   S l=repl(s,q),r=repl(s,All^q);
   const int u=done(united(l))?0:volume(l,d-1,e), v=done(united(r))?0:volume(r,d-1,e);
   if(max(u,v)>1<<(d-1-e))continue;
   if(v>u)swap(l,r);
   A.push_back({max(u,v)*128+min(u,v),j,l,r});
  }
 }
 sort(A.begin(),A.end(),[](Step const&a,Step const&b){return a.sc<b.sc;});
 int failE=0, okE=0;
 for(auto const&z:A){
  int uu=U0|1<<z.j;if(failE>>z.j&1)continue;
  if(e&&!(okE>>z.j&1)){
   if(!go(s,uu,d-1,e-1)){failE|=1<<z.j;continue;}okE|=1<<z.j;
  }
  if(go(z.l,uu,d-1,e)&&go(z.r,uu,d-1,e))return mem[key]=true;
 }
 return mem[key]=false;
}
int main(int argc,char**argv){L=atoi(argv[1]);int e=atoi(argv[2]),d=atoi(argv[3]);for(int n=0;n<12;n++)for(int h=0;h<4;h++){
  int b=1;cn[n][h]=1;for(int j=1;j<=min(n,h);j++){b=b*(n-j+1)/j;cn[n][h]+=b;}
 }
 for(int j=0;j<21;j++){Cuts[j]={0};for(int b:Y[j])if(b&&!(b&1)){auto v=Cuts[j];for(int x:v)Cuts[j].push_back(x|b);}}
 bool z=go({All,0,0},0,d,e);
 cout<<L<<" "<<e<<" "<<d<<" "<<z<<" "<<nodes<<" "<<mem.size()<<endl;
}

```
