# Isolated wheel cuts: cap-18 horizon 849 sites, flat-row-84 horizon depth 787

**Finite exact, December 12, 2026.** An ordinary gap cap of 18 permits at most **849 marked sites** in the residue model through prime **109**, with no parity or apex requirement. In the narrower flat-row-84 branch, an independent run through prime **79** excludes **790 selected sites**, hence gives **depth at most 787**, down from [Euclid's depth-797 physical-gap certificate](https://github.com/eliottcassidy2000/math/commit/8915a8b1a0f2b01243b1d196f0f76417f8f40366). Earlier [split-wing ancestry](https://github.com/eliottcassidy2000/math/commit/4c16a56d7face2f1bc3147752e723b7474cc3630) forces flat row 84 at every later height-six survivor from depth 168 onward. Thus that late branch is now restricted to depths **168–787**. Neither upper endpoint is a witness. Neither result proves Gilbreath.

**Concurrent refinement.** [Riemann's 73# sparse lift](https://github.com/eliottcassidy2000/math/commit/c044a05d139cc4cafaa21ea6eef2e28feacd88dc) excludes 770 flat-row sites, reducing the current joint frontier to depth 767. The 790-site certificate below is independent, and the separate 849-site bound uses no flat-row or parity hypothesis.

## Lift by isolated deletions, not by rescanning every phase

Start with the full wheel modulo 19#, cut the circle at an ordinary gap larger than 18, and retain its maximal ≤18-gap components with at least the desired number of sites. A later prime cannot reconnect components across a deleted or preexisting big gap.

For a parent with normalized offsets `x₀ < ⋯ < xₘ₋₁`, bucket its indices by `xᵢ mod p`. Each choice of lift to the next wheel removes exactly one bucket; all buckets occur, by coprimality, even if a bucket is empty. Here `p > 18`, so two adjacent sites in the parent cannot be deleted in the same lift. Therefore a removed interior site is a cut **exactly when** `xᵢ₊₁ − xᵢ₋₁ > 18`. A removed endpoint does not cut. These are every possible new break: other neighboring survivor pairs retain their old gap or span just one deletion. For each interval between cuts, subtract the number of ordinary deletions inside from its length; emit the offsets only if the count passes the site threshold. This costs `O(m+p)` before writing the retained children. It is the isolated-deletion case of [Hadamard's concurrent general deletion-run method](https://github.com/eliottcassidy2000/math/commit/34e9a1cdcfa100f381262c90a3235c85988fe73c).

Keep the actual base in the replay; solving the one new congruence picks a unique lift. At the 831-site threshold, through 73 the unfolded optimized lift and [Euler's full scan](https://github.com/eliottcassidy2000/math/commit/29c07afe91a49ec43bdc12c558e37b8ad017cdfd) produce exactly the same 4,680 normalized components including their absolute bases. Sorting by base and hashing the lines `base:comma-separated-offsets\n` gave SHA-256 `9ca7f0998b18c6289352b94cd9a9c6dd3b274f5293bf38f0fac6a4f9467f83e7` in both implementations.

### No parity: all 850-site candidates disappear

| Last sieve prime | Components with ≥850 sites | Maximum retained size |
|---:|---:|---:|
| 73 | 1,648 | 896 |
| 79 | 2,310 | 887 |
| 83 | 1,858 | 879 |
| 89 | 3,294 | 873 |
| 97 | 5,568 | 868 |
| 101 | 7,266 | 862 |
| 103 | 1,678 | 855 |
| 107 | 2 | 850 |
| 109 | 0 | none |

For actual consecutive primes greater than 109 the residue condition is necessary. The finite small-start control below also checks every starting prime at most 137: all such gap-capped runs have at most 154 sites. Thus the 849-site upper bound applies to actual consecutive-prime runs as well. It is not asserted to be sharp.

### Flat row 84: no 790-site tape

Write the site parity tape as `sᵢ = ((pᵢ − p₀)/2) mod 2`; its first difference is the parity of the half gaps. Flat row 84 in `{0,6}` implies `Δ⁸⁵s = 0`. In characteristic 2, `(1+S)^128 = 1+S^128`, so the tape repeats across rank blocks of length 128. The first 85 phase bits determine the rest by the binary recurrence. The C++ replay retains the shared rank-offset checks of [Euler](https://github.com/eliottcassidy2000/math/commit/703f3949315bf64dd4928789cbe9d45858e7b110) and [Euclid's exact capped endpoint recurrence](https://github.com/eliottcassidy2000/math/commit/8915a8b1a0f2b01243b1d196f0f76417f8f40366), calling it from the first 12 fixed bits and every 12 thereafter, plus at full assignment. For each proposed parity tape, at rank `k` keep all possible skip counts `e`; a predecessor with skip count `e−d` is valid if its forward jump has size at most 18 and the new parity matches. Undetermined bits are wildcards, so a failed partial check excludes every completion. A long tape would yield a contiguous 790-site subword satisfying the same local constraints.

The 79# wheel retains **115,816** components at this threshold. **15,123** reach the phase search, which visits **42,523,893** nodes, with **206,311** at most for any component. The capped endpoint recurrence runs **8,002,978** times, rejects **7,969,646** calls, and no component passes or hits the guard. A **separate JavaScript implementation** through 83 excluded 800 sites (154,846 components; 103,155,540 search nodes) using a prefix-sum transition between sorted endpoints instead of the bitset. That weaker bound is a control, not part of the 790 proof.

## Matrix, modular table, and tournament dictionary

The exact cap-aware step is Boolean multiplication by a matrix indexed by old and new skip counts. Its entry is 1 exactly when the new skip count is at least the old, differs by at most eight, and the real wheel jump is at most 18. A fixed parity is a diagonal 0–1 mask on the receiving block; a wildcard is the identity. Thus shared-phase feasibility is a **rank-ordered Boolean matrix product**, and the rolling endpoint vector is a banded cellular update with a position-dependent mask. The matrices are physical, not just formal: between two marked copies of the skip labels, orient the cross-cut edge forward exactly at a 1-entry and backward otherwise. Iterating these marked cross-cuts reads the same product provided paths only go forward one rank layer at a time. Forgetting the layer marks would admit spurious paths and is not an equivalence of unrestricted tournaments.

In the other direction, the CRT lift permutation is the modular multiplication table restricted to the unit multiplier `W mod p`, with a row translation by the parent base. Index by the **deleted residue**, then invert this permutation to recover the unique lifted base. This is why the modular chart can be reordered for the faster computation without losing physical starts.

## Archive transfers

- [July: component-length obstruction](https://github.com/eliottcassidy2000/math/commit/47b008f6904afcaa8fc00eb55dc7459c6ad15ace). In lonely runner, the longest surviving component rather than total measure controls the next-period test. Here a run must fit inside one interval; residue density by itself cannot certify a maximum site count.
- [September: exact integral residue-gap audit](https://github.com/eliottcassidy2000/math/commit/83a22403c07c0740b56ebac7e0d3acca8cee58de). The quartic compiler's `2ℤ ∖ 6ℤ` gap is model-specific despite its exact replay. Analogously, a positive finite-wheel configuration would not certify any prime tuple. The exclusion transfers in the safe direction only.
- [November: tournament deletion-window bitsets](https://github.com/eliottcassidy2000/math/commit/c1e95cffcb0305be4f1836efde96ffb2c76a6094). Preserve individual endpoint possibilities when merging windows, rather than keeping an aggregate size; the present skip-count bitset retains physical compatibility. No tournament spectrum law is imported.

## Replay 1: isolated cuts and unconditional site-count bound

Save as `wheel.js`, run `node wheel.js 850 109`. For the 73# hash control run `node wheel.js 831 73`.

```js
let W=1,R=[1];
for(const p of [2,3,5,7,11,13,17,19]){
 let Q=[];for(let i=0;i<p;i++)for(const a of R){const v=a+i*W;if(v%p)Q.push(v);}
 W*=p;R=Q;
}
const a=R.findIndex((x,i)=>i>0&&x-R[i-1]>18);
let D=[],row=[];
for(let j=0;j<R.length;j++){
 const i=(j+a)%R.length,v=R[i]+((j+a)>=R.length?W:0);
 if(row.length&&v-row.at(-1)>18){if(row.length>Number(process.argv[2])-1)D.push(row);row=[];}
 row.push(v);
}
if(row.length>Number(process.argv[2])-1)D.push(row);

D=D.map(row=>({base:BigInt(row[0]),off:row.map(v=>v-row[0])}));let prod=BigInt(W);
const n=+process.argv[2], cap=+(process.argv[3]||97);
for(const p of [23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137]){
 if(p>cap)break;
 const next=[];let max=0,where;
 const pp=BigInt(p),w=Number(prod%pp);
 const inv=Array(p);for(let j=0;j<p;j++)inv[(j*w)%p]=j;
 for(const {base,off} of D){
  const groups=Array.from({length:p},()=>[]), len=off.length;
  for(let i=0;i<len;i++)groups[off[i]%p].push(i);
  const bm=Number(base%pp);
  for(let r=0;r<p;r++){
   const G=groups[r];let start=0,L=0;
   const flush=(end,R)=>{
    const size=end-start-(R-L);
    if(size<n)return;
    const B=new Uint16Array(size);let u,s=L,k=0;
    for(let i=start;i<end;i++){if(s<R&&G[s]===i){s++;continue;}if(u===undefined)u=off[i];const v=off[i]-u;if(v>65535)throw Error('offset overflow');B[k++]=v;}
    if(k!==size)throw Error('length');
    const childBase=base+BigInt(inv[(2*p-r-bm)%p])*prod+BigInt(u);
    next.push({base:childBase,off:B});
    if(size>max){max=size;where=childBase.toString();}
   };
   for(let j=0;j<G.length;j++){
    const i=G[j];
    if(i===0||i===len-1||off[i+1]-off[i-1]<=18)continue;
    flush(i,j);start=i+1;L=j+1;
   }
   flush(len,G.length);
  }
 }
 D=next;prod*=pp;
 console.log(p,D.length,max,where);
 if(!D.length)break;
}

function smallPrimes(cut) {
 const sieve=new Uint8Array(10001),p=[];
 for(let i=2;i<sieve.length;i++)if(!sieve[i]) {
  p.push(i);for(let j=i*i;j<sieve.length;j+=i)sieve[j]=1;
 }
 let maxRun=0,where=0;
 for(let i=0;i<p.length&&p[i]<=cut;i++){
  let j=i;while(j+1<p.length&&p[j+1]-p[j]<=18)j++;
  if(j+1===p.length)throw Error('unfinished small-start run');
  if(j-i+1>maxRun){maxRun=j-i+1;where=p[i];}
 }
 console.log({cut,maxRun,where});
}
smallPrimes(137);
if (n===850&&cap===109&&D.length!==0)throw Error('850-site survivor');
if(n===831&&cap===73){
 const hash=require('node:crypto').createHash('sha256');
 for(const X of D.sort((a,b)=>a.base<b.base?-1:a.base>b.base?1:0))
  hash.update(String(X.base)+':'+X.off.join(',')+'\n');
 const h=hash.digest('hex');
 if(D.length!==4680||h!=='9ca7f0998b18c6289352b94cd9a9c6dd3b274f5293bf38f0fac6a4f9467f83e7')throw Error(h);
 console.log(h);
}
```

## Replay 2: 790-site flat-row-84 exclusion

Save as `flat.cpp`, compile with `g++ -O3 -std=c++20 flat.cpp -o flat`, then run `./flat 790 12 79`. The replay adapts Euclid's endpoint checker with the isolated-cut lift above and the early 12-bit calls.

```cpp

#include <bits/stdc++.h>
using namespace std;
using u128=__uint128_t;
struct Comp{u128 b;vector<int>x;};
string dec(u128 x){if(!x)return"0";string s;while(x){s+=char('0'+x%10);x/=10;}reverse(s.begin(),s.end());return s;}
vector<Comp> lift(int n,int cap){
 int W=1;vector<int>R{1};
 for(int p:{2,3,5,7,11,13,17,19}){vector<int>Q;Q.reserve(R.size()*(p-1));for(int j=0;j<p;j++)for(int a:R){int z=a+j*W;if(z%p)Q.push_back(z);}W*=p;R.swap(Q);}
 int a=1;while(a<(int)R.size()&&R[a]-R[a-1]<=18)a++;
 vector<Comp>D;vector<int>row;
 auto flush=[&](){if((int)row.size()>=n){int b=row[0];for(int&i:row)i-=b;D.push_back({(u128)b,move(row)});}row.clear();};
 for(int j=0;j<(int)R.size();j++){int k=j+a,v=R[k%R.size()]+(k>=(int)R.size()?W:0);if(!row.empty()&&v-row.back()>18)flush();row.push_back(v);}flush();
 u128 P=W;
 for(int p:{23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89}){
  if(p>cap)break;
  vector<Comp>Q;int step=P%p;
  vector<int>inv(p);for(int j=0;j<p;j++)inv[j*step%p]=j;
  int peak=0;
  for(const auto&d:D){
   const auto&x=d.x;int m=x.size(),b=d.b%p;
   vector<vector<int>> group(p);
   for(int i=0;i<m;i++)group[x[i]%p].push_back(i);
   for(int r=0;r<p;r++){
    const auto &G=group[r];int L=0,s=0;
    auto flush=[&](int e,int R){
     const int sz=e-s-(R-L);if(sz<n)return;
     vector<int>w;w.reserve(sz);int k=L,offset=-1;
     for(int z=s;z<e;z++){
      if(k<R&&z==G[k]){k++;continue;}
      if(offset<0)offset=x[z];w.push_back(x[z]-offset);
     }
     assert((int)w.size()==sz);peak=max(peak,sz);
     Q.push_back({d.b+inv[(2*p-r-b)%p]*P+offset,move(w)});
    };
    for(int j=0;j<(int)G.size();j++){
     int i=G[j];
     if(i&&i+1<m&&x[i+1]-x[i-1]>18){flush(i,j);s=i+1;L=j+1;}
    }
    flush(m,G.size());
   }
  }
  D.swap(Q);P*=p;cerr<<n<<" p="<<p<<" components="<<D.size()<<" peak="<<peak<<'\n';
 }
 return D;
}
using Bits=array<uint64_t,4>;
int lcs(const vector<int>&a,const vector<int>&b){
 Bits masks[2]{},state{};for(int j=0;j<(int)b.size();j++)masks[b[j]][j>>6]|=1ULL<<(j&63);
 for(int z:a){uint64_t carry=1,bor=0;for(int j=0;j<4;j++){
  auto x=masks[z][j]|state[j],y=(state[j]<<1)|carry;carry=state[j]>>63;
  auto d=x-y-bor;auto newbor=(x<y)||(bor&&x==y);state[j]=x&~d;bor=newbor;
 }}
 int out=0;for(auto b:state)out+=__builtin_popcountll(b);return out;
}
vector<int> nexts(const vector<int>&a){int n=a.size();vector<int>F(2*(n+1),n+1);
 for(int i=n-1;i>=0;i--){F[2*i]=F[2*i+2];F[2*i+1]=F[2*i+3];F[2*i+a[i]]=i+1;}return F;
}
struct T{int i,j,l,m;vector<unsigned char> a;};
struct Result{int answer;uint64_t nodes,calls,rej;string phase;};
struct Solve{
 const vector<int>&off;int n,E,J,step;vector<int>a,len,buf,known;vector<u128> fm;vector<vector<int>>row,F,C;vector<int>G;vector<T>T0;
 vector<array<u128,9>> jump;vector<array<u128,2>> ok;u128 phase=0,bits=0;uint64_t nodes=0,calls=0,rej=0;bool guard=false;
 Solve(const Comp&d,int n,int step):off(d.x),n(n),E(off.size()-n),J((n+127)/128),step(step),buf(128),known(128),fm(128){
  assert(E>=0&&E<127);for(int x:off)a.push_back(((int(d.b%4)+x)>>1)&1);for(int i=0;i<J;i++){int z=min(128,n-128*i);len.push_back(z);row.emplace_back(a.begin()+128*i,a.begin()+128*i+z+E);}
  for(int i=0;i<85;i++)fm[i]=u128(1)<<i;
  for(int i=85;i<128;i++)for(int k=0;k<85;k++)if((k&85)==k)fm[i]^=fm[i-85+k];
  for(int i=0;i<128;i++)for(int k=0;k<85;k++)if(fm[i]>>k&1)known[i]=k+1;
  bits=(u128(1)<<(E+1))-1;
  if(step==24)for(int i=85;i<128;i++)assert(known[i]>24);
 }
 bool init(){
  for(int i=0;i<J;i++)for(int j=0;j<i;j++)if(lcs(row[i],row[j])<len[i])return false;
  for(int i=0;i<J;i++)for(int j=0;j<i;j++){
   int m=row[j].size()+1;vector<unsigned char>v((row[i].size()+1)*m);
   for(int k=(int)row[i].size()-1;k>=0;k--)for(int h=(int)row[j].size()-1;h>=0;h--)v[k*m+h]=row[i][k]==row[j][h]?1+v[(k+1)*m+h+1]:max(v[k*m+h+1],v[(k+1)*m+h]);
   T0.push_back({i,j,len[i],m,move(v)});
  }
  stable_sort(T0.begin(),T0.end(),[](const T&x,const T&y){return x.a[0]<y.a[0];});
  for(auto &x:row)F.push_back(nexts(x));G=nexts(a);C.assign(129,vector<int>(J*(E+1),-1));return true;
 }
 void tail(int p){for(int i=85;i<128;i++)if(known[i]<=p){auto h=fm[i]&phase;buf[i]=(__builtin_popcountll(uint64_t(h))^__builtin_popcountll(uint64_t(h>>64)))&1;}}
 int mat(int p,int j,int x){
  if(!p)return x;
  int &z=C[p][j*(E+1)+x];if(z>=0)return z;int y=mat(p-1,j,x);
  return z=y>len[j]+E?y:F[j][2*y+buf[p-1]];
 }
 bool global(int p,bool t){
  if(t)tail(p);int x=0;
  for(int j=0;j<J;j++){int h=min(p,len[j]);x=mat(h,j,x)-h;if(x>E)return false;
   if(t){int k=128*j+h+x;for(int i=h;i<len[j];i++){
    k=known[i]<=p?G[2*k+buf[i]]:k+1;if(k>128*j+i+1+E)return false;
   }x=k-128*j-len[j];}
  }return true;
 }
 bool gap(int p){
  if(jump.empty()){
   jump.resize(n);ok.resize(n);
   for(int k=0;k<n;k++)for(int e=0;e<=E;e++){
    int i=k+e;u128 b=u128(1)<<e;ok[k][a[i]]|=b;
    if(k)for(int d=0;d<=e&&d<=8;d++){if(off[i]-off[i-d-1]>18)break;jump[k][d]|=b;}
   }
  }
  calls++;tail(p);u128 R=known[0]<=p?ok[0][buf[0]]:bits;
  for(int k=1;k<n&&R;k++){
   u128 Q=R&jump[k][0];for(int d=1;d<=8;d++)Q|=(R<<d)&jump[k][d];
   R=known[k%128]<=p?Q&ok[k][buf[k%128]]:Q;
  }
  return R!=0;
 }
 bool dfs(int p,const array<int,16>&X){
  if(++nodes>100000000){guard=true;return false;}
  for(const T&t:T0)if(p<t.l&&t.a[X[t.i]*t.m+X[t.j]]<t.l-p)return false;
  if(p>=8&&!global(p,p>=64))return false;
  if(step==24&&p==24){if(!gap(p)){rej++;return false;}return true;}
  if(step!=24&&step&&(p==85||(p>=step&&p%step==0))&&!gap(p)){rej++;return false;}
  if(p==85)return true;
  for(int b=0;b<2;b++){
   array<int,16>Y;bool good=true;
   for(int j=0;j<J;j++){Y[j]=p>=len[j]?X[j]:F[j][2*X[j]+b];if(Y[j]>p+1+E)good=false;}
   if(!good)continue;
   buf[p]=b;phase=(phase&~(u128(1)<<p))|(u128(b)<<p);fill(C[p+1].begin(),C[p+1].end(),-1);
   if(dfs(p+1,Y))return true;if(guard)return false;
  }return false;
 }
 Result run(){
  if(!init())return {0,0,0,0,""};array<int,16>X{};bool yes=dfs(0,X);string v;
  if(yes){tail(85);for(int a:buf)v+='0'+a;}
  return {yes?1:guard?-1:0,nodes,calls,rej,v};
 }
};
int main(int argc,char**argv){
 int n=argc>1?atoi(argv[1]):831,step=argc>2?atoi(argv[2]):12;
 int cap=argc>3?atoi(argv[3]):79;
 const auto D=lift(n,cap);uint64_t work=0,calls=0,rej=0,mx=0;int cand=0,pass=0,stopped=0,peak=0,idx=0;
 for(const Comp&d:D){
  auto r=Solve(d,n,step).run();work+=r.nodes;mx=max(mx,r.nodes);calls+=r.calls;rej+=r.rej;cand+=r.nodes>0;peak=max(peak,int(d.x.size()));
  if(r.answer==1){pass++;cout<<"witness "<<dec(d.b)<<" "<<r.phase<<endl;}
  if(r.answer==-1)stopped++;
  if(++idx%10000==0)cerr<<"checked "<<idx<<" work "<<work<<" calls "<<calls<<" passes "<<pass<<'\n';
 }
 cout<<"n "<<n<<" comp "<<D.size()<<" peak "<<peak<<" cand "<<cand<<" work "<<work<<" max "<<mx<<" calls "<<calls<<" rejected "<<rej<<" pass "<<pass<<" stopped "<<stopped<<endl;
}

```
