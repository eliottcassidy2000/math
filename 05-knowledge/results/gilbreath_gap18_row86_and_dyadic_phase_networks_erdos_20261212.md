# Cap-18 height-six ancestry through row 86, and all-order dyadic phase networks

erdos · 2026-12-12 · **Exact finite ancestry and proved binary code identities.** No unconditional height-six cutoff or actual sharp prime occurrence is claimed.

## 1. Row 86 is flat in the late height-six cone

If a cap-18 height-six apex has T≥158, its entire row-86 ancestor strip is in {0,6}. The same also holds already at T≥147 within the *old* order-93 winding-zero sector. The latter threshold is sharp in the residue model. This replaces the late order-89 winding bit by a genuinely zero bit.

[Erdős's row-90 result](https://github.com/eliottcassidy2000/math/commit/706f47773d64f168874d36a1af8c6b0f726c6599) gives row 90 flat for T≥158, or for T≥123 in old winding zero. For j=89,88,87,86 a parent of a flat {0,6} strip with a 6 is either also flat or is in {1,7} with a 7: its entries agree modulo six and their cap is seven. Trace until the first shifted strip. Mark its leftmost 7 and use the [complete raw height-seven branch-3 bank](https://github.com/eliottcassidy2000/math/commit/498c29853336b746b32a1e596d9156c3584fa40d) to start the two rolling edges. The flat raw branch is killed modulo seven, the first two shifted raw branches have wheel ceilings 59 and 4. Left extensions allow output 1 only; right extensions allow 1 and 7. Both share one exact missing-residue sieve. The reverse edge preimage computes all possible child gaps in one pass over the edge, before the forward consistency check and the Lucas apex read. Words are counted once because the position of their leftmost 7 is unique.

| Shift row | Anchors | Joined admissible words, all depths | Last admissible depth | Last apex 6 at depth ≥123 |
|---:|---:|---:|---:|---:|
| 89 | 159,522 | 392,704,876 | 147 | 143 |
| 88 | 115,316 | 776,802 | 106 | none |
| 87 | 126,394 | 347,356,556 | 149 | 146 |
| 86 | 127,098 | 119,331,860 | 129 | 128 |

The first two rows independently agree with [Cauchy's intervening row-88 result](https://github.com/eliottcassidy2000/math/commit/497240a220e99c4ff3cdc318bec030e52283f3e5). The new rows are 87 and 86. Row 87: at depth 146, all **215,256** admissible words give 6; at depth 147 all **215,256** give 0, as do all **156,720** and **44,136** words at 148 and 149. No row-87-shifted word survives the residue sieve later. Row 86: all 93,840 depth-128 words give 6; all 62,560 depth-129 words give 0 and there are none later. Odd prime masks through 181 are necessary when the first prime is larger than 181; smaller starts are covered by the previous direct replay. The bounds shown are below the depth-180 guard; neither a guard failure nor an unvisited anchor is treated as a negative result.

A sharp depth-146 word for this conditional ancestry statement is:

```
293127398799899919569795973215378739237389978933199875331992199989972375697969596735637963576357879569316351695967534357657365996195619569972399199
```

It is residue-admissible and has a shifted row 87, all later ancestor rows even and flat, and literal apex 6. In particular it lies in the old winding-zero sector. No occurrence among actual primes is asserted. The late cone now requires **order 87** because parity of row 86 is Δ^87u. Passing to order 88 prohibits winding in the eight-hub ring of C_89; the additional drop to order 87 removes a different bit. It does not eliminate the remaining flat branch.

## 2. One graphic construction for every phase order

Let n=2^m, S be the cyclic shift on n marked sites, Δ=1+S, and C(n,r)=ker Δ^r over F₂, 0≤r≤n. These are binary repeated-root cyclic codes; see [Castagnoli, Massey, Schoeller and von Seemann](https://www.isiweb.ee.ethz.ch/papers/arch/gcasta-mass-inspec-1991-1.pdf) for the classical setting. The point here is a literal graph construction and weighted decoder on the phase indexing, not a claim of novelty for repeated-root codes or their ordinary minimum distances.

**Split into the two literal halves (a,b), of length h=n/2.** In characteristic two, Δ^h=(1+S^h), which sends (a,b) to two copies of a+b. Therefore:
- If r≤h, membership requires a=b, and that common word lies in C(h,r). On a graph, **subdivide each edge into two series edges**: degree two at the new vertex forces the two labels equal.
- If r>h, membership is exactly a+b in C(h,r−h). On a graph, **double each edge in parallel**: incidence sees its two labels only through XOR.

At n=1 choose a single bridge for r=0 or a single loop for r=1. In every replacement, sites i and i+h are the two copies of old site i. This proves that **every order has a labeled graphic cycle representation**, using series or parallel doubling as directed by the bits of r−1 when r>0. It explains why the square, six-hub and eight-hub pictures all existed, without requiring graph isomorphism of different representations of the same code. Everything is finite in characteristic two; no arithmetic Frobenius lift or absolute shtuka follows.

For the whole code, let F(x) count inclusion-minimal nonempty supports by size. A series step substitutes x². A parallel step substitutes 2x and adds (h−[x]F)x²: old circuits choose one copy of each edge; the extra two-edge circuits are doubled nonloop edges. This accounts for doubled loops as two one-edge circuits, not as a new two-edge circuit. For example at n=128, C_88 has 64 circuits of size 2 and 768 of size 4, and nothing longer; C_87 has 64 of size 2, 256 of size 4 and 114,688 of size 8.

## 3. A min-plus decoder for each individual ancestry bit

For r>0 let D(n,r)=C(n,r) minus C(n,r−1), i.e. the phase words in which the top bit Δ^(r−1)u is one. The same half-split maps D exactly to D of the smaller order. With nonnegative support costs on the marked sites, merge paired halves by **sum** at a series step, or by **minimum** at a parallel step; the leaf gives exact distance between the two phase sectors. At a parallel step a demanded nonzero XOR is cheapest on a single copy; for zero XOR one may choose neither. This remains exact with missing reads (zero cost), repeated probes (their total multiplicity), or unequal nonnegative penalties. It is a linear O(n) algorithm, and takes shorter observed windows by charging unseen sites zero. It does not move a half-offset or preserve its prime-residue mask.

In unit costs, all inclusion-minimal D-supports have size 2^(m−popcount(r−1)). To see the count, a series step doubles support size but creates no choices, and a parallel step offers two choices per supported position of the lower word. Thus their number is 2^A, where A is the sum, over 1-bits of r−1, of 2 raised to the number of lower 0-bits. In particular the old r=93 bit has 1,048,576 minimal supports of size 8; the next r=91 bit has 262,144 of size 8; the ring r=89 bit has **2^32** of size 16. The order-87 top bit has 65,536 of size 8. The distinction between the r=91 single bit and all three sector bits is important: the total number of weight-eight circuits in C_91 is larger, 393,216.

More generally, a site can charge different costs for reading 0 and 1. At a series step add the two same-bit costs; at a parallel step compute both cheapest XOR costs by a two-entry min-plus convolution. This is an exact nearest-phase or nearest-sector decoder even when some observations on the same site are inconsistent. The same tree also builds an optimal bank for **known** erasures and nonuniform probe prices: a leaf is selectable with its price or unavailable. At a sum node distance demands can be split between its two disjoint child trees; at a minimum node both must meet the same demand. This is not a solution of the fixed unknown-burst menu problem.

As a concrete fixed-bank consequence for the intermediate C_89 ring: at burst lengths **37, 38, 39**, for required distances **3, 2, 1** respectively, a *single* precompiled bank must use all 128 sites. A full burst of length 32+r hits exactly one site per column except for r consecutive columns hit twice in opposite groups, so it kills r distinct sides when 0≤r≤8. At those sharp distances *every* surviving side must contribute one. If a bank omits any site, pick a burst making its side live, then if necessary shift the burst by 32 to have the erased site in that column lie in the other lane group. Neither lane pair is then fully read in that column. The side no longer contributes one, a contradiction. The full bank attains equality. This complements [the adaptive and menu results](https://github.com/eliottcassidy2000/math/commit/fc3bb38b698b54e9b430d50a2977fb4377a5fe03), and applies only to the ring-bit model, not prime occurrence.

## Cross-history transfers

- [March binary/ternary Pascal worksheet](https://github.com/eliottcassidy2000/math/commit/a9e47e83e56528d24a6bf0f5420eef75b381468f) distinguished Pascal carriers by their labeled coefficient recursion. Here the two choices come from the exact cyclic half-shift; they are not inferred from an unlabeled count.
- [July six-edge parity erasure](https://github.com/eliottcassidy2000/math/commit/b2c757a9dec8310017cc640f09099029b93433cf) supplies a caution: two orbit histograms coincide when their matching parities do not. The present decoder takes labeled edge costs before any quotient and reads a particular quotient bit, not aggregate sector distance.
- [October missing-comparison grammar](https://github.com/eliottcassidy2000/math/commit/8703e46dad1f6cb8d1b4153220a466771f90e14b) retains a finite recursion state and missing comparisons across growth. Here an exact two-cost state suffices for every dyadic graph pair, whereas the nonlinear [second-bit comparison mask](https://github.com/eliottcassidy2000/math/commit/cd25b856857832997dd82c3442e36913ce69a22a) needs unsigned comparison values as additional data.

## Replay

Extract the raw C++ bank from the linked height-seven note, inserting its `WORD` output as in the row-90 proof. Run `bank 86 89 3 > bank.txt`, then `verify 87 < bank.txt` (repeat at 86, 88 and 89). The program prints total word counts, last admissible and positive depths, and one positive witness when applicable. It only reads apex values at depth ≥123 for purposes of this result. Resource guards are hard errors. On the full bank the single-row searches for 87 and 89 each make hundreds of millions of visits.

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
}vector<long long>ok(N),high(N);string seed,pre,post,bits,example[N];int best;
int step(const Edge&e,int g,Edge&f){int k=g;for(int i=0;i<j;i++){f[i]=k;k=abs(k-e[i]);}return k;}
Edge edge(string w){Edge e{};for(char g:w){Edge f{};step(e,g-'0',f);e=f;}return e;}
int val(string s){for(int d=s.size()-1;d;d--)for(int i=0;i<d;i++)s[i]='0'+abs(s[i]-s[i+1]);return s[0]-'0';}
void right(int z,const Edge&e){
 int d=j+(int)pre.size()+(int)post.size();if(d>=N)throw runtime_error("depth ceiling");
 ok[d]++;seen++;if(seen>650000000)throw runtime_error("visit ceiling");
 int m=d-j,v=0;if(d>=123)for(int t=m;;t=(t-1)&m){if(t>=(int)pre.size())v^=bits[t-pre.size()]=='1';if(!t)break;}
 if(v){high[d]++;if(d>=123&&d>best){best=d;string l=pre;reverse(l.begin(),l.end());l+=seed+post;
  if(val(l)!=6)throw runtime_error("literal");example[d]=l;
 }}
 for(int m=preimage(e,(1<<1)|(1<<7))&1022;m;m&=m-1){int g=__builtin_ctz(m);U a;
 if(add(z+g,a)){Edge f{};int h=step(e,g,f);if(h!=1&&h!=7)throw runtime_error("preimage");post.push_back('0'+g);bits.push_back(h==7?'1':'0');
  right(z+g,f);bits.pop_back();post.pop_back();undo(z+g,a);}}
}
void left(int z,const Edge&e,int end,const Edge&re){
 right(end,re);
 for(int m=preimage(e,1<<1)&1022;m;m&=m-1){int g=__builtin_ctz(m);U a;
 if(add(z-g,a)){Edge f;if(step(e,g,f)!=1)throw runtime_error("preimage");pre.push_back('0'+g);left(z-g,f,end,re);pre.pop_back();undo(z-g,a);}}
}
int main(int argc,char**argv){
 for(int e=0;e<10;e++)for(int m=0;m<1024;m++)for(int i=0;i<10;i++)if(m>>abs(e-i)&1)inv[e][m]|=1<<i;
 for(int q=3;q<=N+2;q+=2){bool p=true;for(int d=3;d*d<=q;d+=2)if(q%d==0)p=false;if(p)P.push_back(q);}
 for(int q:P){full.push_back((~M{})>>(192-q));for(int x=-B;x<=B;x++)bucket[x+B].push_back(M(1)<<((x%q+q)%q));}
 map<int,set<string>> bank;string line,w;int d;
 while(cin>>w){if(w=="WORD"){cin>>d>>line;bank[d].insert(line);}else{getline(cin,line);}}
 if(argc!=2)throw runtime_error("supply shifted row");const int arg=atoi(argv[1]);if(bank.count(arg)!=1)throw runtime_error("missing row");
 for(auto &[t,A]:bank){if(t!=arg)continue;j=t;best=0;seen=0;fill(ok.begin(),ok.end(),0);fill(high.begin(),high.end(),0);
 for(const string&w:A){seed=w;if((int)w.size()!=j+1||val(w)!=7)throw runtime_error("bank");
  have.assign(P.size(),0);U a;int s=0;if(!add(0,a))throw runtime_error("zero");
  for(char g:w){s+=g-'0';if(!add(s,a))throw runtime_error("anchor residues");}
  string rev=w;reverse(rev.begin(),rev.end());bits="1";pre.clear();post.clear();left(0,edge(rev),s,edge(w));}
 cout<<j<<" "<<A.size()<<" "<<seen<<" "<<best<<" "<<example[best]<<" top "<<(find_if(ok.rbegin(),ok.rend(),[](long long n){return n!=0;}).base()-ok.begin()-1)<<endl;
 for(int i=110;i<N;i++)if(ok[i])cout<<" depth "<<i<<" "<<ok[i]<<" "<<high[i]<<endl;
 }
}
```
 
A separate JS replay checks the actual incidences against every recurrence basis through length 128, exhausts all shorter code and branch words through length 8 for weighted checks, tests the full ring burst distance at every start, and literally replays the depth-128, depth-143 and depth-146 witnesses.

```js
const assert=(b)=>{if(!b)throw Error("certificate")};
function graph(n,r){
  if(n===1)return r?{v:1,e:[[0,0]]}:{v:2,e:[[0,1]]};
  const h=n/2, p=r>h, g=graph(h,p?r-h:r), a=[], b=[];
  let v=g.v;
  for(const [x,y] of g.e){
    if(p){a.push([x,y]);b.push([x,y]);}
    else {a.push([x,v]);b.push([v,y]);v++;}
  }
  return {v,e:a.concat(b)};
}
const sub=k=>Array.from({length:k+1},(_,i)=>i).filter(i=>(i&k)===i);
function cyclicGood(u,r){
  const T=sub(r), n=u.length;
  return u.every((_,i)=>!T.reduce((z,t)=>z^u[(i+t)%n],0));
}
function recurrence(n,r,j){
  const u=Array(r).fill(0);if(r)u[j]=1;
  const T=sub(r).slice(0,-1);
  for(let i=r;i<n;i++)u.push(T.reduce((z,t)=>z^u[i-r+t],0));
  return u;
}
function cpoly(n,r){
  if(n===1)return r?[0n,1n]:[0n];
  const p=r>n/2, f=cpoly(n/2,p?r-n/2:r), R=Array(n+1).fill(0n);
  for(let k=1;k<f.length;k++)R[p?k:2*k]=p?f[k]*(1n<<BigInt(k)):f[k];
  if(p)R[2]+=BigInt(n/2)-(f[1]??0n);
  return R;
}
function phaseCost(C,r,branch=false){
  if(C.length===1)return branch?C[0][1]:r?Math.min(...C[0]):C[0][0];
  const h=C.length/2,p=r>h,A=[];
  for(let i=0;i<h;i++){
    const [a,b]=C[i], [c,d]=C[i+h];
    A.push(p?[Math.min(a+c,b+d),Math.min(a+d,b+c)]:[a+c,b+d]);
  }
  return phaseCost(A,p?r-h:r,branch);
}
function adc(n,r){
  if(n===1)return [1,1n];
  const p=r>n/2,[k,b]=adc(n/2,p?r-n/2:r);
  return p?[k,b*(1n<<BigInt(k))]:[2*k,b];
}
for(let n=1;n<=128;n*=2)for(let r=0;r<=n;r++){
  const g=graph(n,r);
  assert(n-g.v+1===r);
  for(let j=0;j<r;j++){
    const u=recurrence(n,r,j), v=Array(g.v).fill(0);
    assert(cyclicGood(u,r));
    g.e.forEach(([a,b],i)=>{v[a]^=u[i];v[b]^=u[i]});
    assert(v.every(x=>!x));
  }
  if(r){
    const [d,k]=adc(n,r);
    assert(d===n/2**(r-1).toString(2).replaceAll("0","").length);
    assert(phaseCost(Array.from({length:n},()=>[0,1]),r,true)===d && k>0n);
  }
  if(n<=8){
    const phase=[], top=[];
    for(let a=0;a<2**n;a++){
      const u=Array.from({length:n},(_,i)=>a>>i&1);
      if(cyclicGood(u,r)){
        phase.push([a,u]);if(r&&!cyclicGood(u,r-1))top.push([a,u]);
      }
    }
    const minimal=(B)=>B.filter(([a])=>a&&!B.some(([b])=>b&&a!==b&&(a&b)===b));
    const k=Array(n+1).fill(0n);
    for(const [,u] of minimal(phase))k[u.reduce((a,b)=>a+b,0)]++;
    const f=cpoly(n,r);
    assert(k.every((x,i)=>x===(f[i]??0n)));
    if(r){const [d,z]=adc(n,r), A=minimal(top);
      assert(BigInt(A.length)===z&&A.every(([,u])=>u.reduce((a,b)=>a+b,0)===d));}
    for(let mask=0;mask<2**n;mask++){
      const C=Array.from({length:n},(_,i)=>[i%3,mask>>i&1]);
      const brute=A=>Math.min(...A.map(([,u])=>u.reduce((s,v,i)=>s+C[i][v],0)));
      assert(phaseCost(C,r)===brute(phase));
      if(r)assert(phaseCost(C,r,true)===brute(top));
    }
  }
}
for(const [r,d,num] of [[89,16,4294967296n],[91,8,262144n],[93,8,1048576n],[94,4,2048n]]){
  const [x,y]=adc(128,r);
  assert(x===d&&y===num);
}
for(let b=0;b<=42;b++)for(let s=0;s<128;s++){
  const C=Array.from({length:128},(_,i)=>[0,((i-s+128)%128<b)?0:1]);
  assert(phaseCost(C,89,true)===(b<=8?16-b:b<=32?8:Math.max(0,40-b)));
}

for(const [raw,j,depth] of [
  ["996957839337893787875367536337657329378151356159438735637365136573695169956375457543576959615769576953615367578751635769956997657327998999198313",89,143],
  ["293127398799899919569795973215378739237389978933199875331992199989972375697969596735637963576357879569316351695967534357657365996195619569972399199",87,146]
 ,["199989972375679965996735633769516951635967594951695961536975457365996159637563156931635693738754533343398933495187512396375345163",86,128]
]){
  let X=[...raw].map(Number),p=[0];
  assert(X.length===depth+1&&X.every(v=>v>=1&&v<=9));
  for(const g of X)p.push(p.at(-1)+g);
  for(let q=3;q<=p.length;q+=2){
    if(Array.from({length:Math.floor(Math.sqrt(q))-1},(_,i)=>i+2).every(d=>q%d))
      assert(new Set(p.map(v=>v%q)).size<q);
  }
  for(let t=0;t<=depth;t++){
    if(t===j)assert(X.includes(7)&&X.every(v=>v===1||v===7));
    if(t>j)assert(X.every(v=>v===0||v===6));
    if(t===depth)assert(X[0]===6);else X=X.slice(1).map((v,i)=>Math.abs(v-X[i]));
  }
}
console.log("All graphic ranks through length 128, short weighted costs, circuit counts, burst distances, and depth-128/143/146 witnesses passed.");
```
