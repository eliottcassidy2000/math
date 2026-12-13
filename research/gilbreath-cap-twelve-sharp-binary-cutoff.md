# Gap cap twelve reaches binary at cut 68, sharply over all prime wheels

**Proved by exact finite certification.** In a block of consecutive primes greater than **23** with raw gaps at most **12**, the normalized gap triangle (g=\mathrm{gap}/2-1) is binary at **cut 68**, wherever the cut is defined. Above **19** the analogous guaranteed cut is **70**. At cut 68 the actual integer value is the XOR of just four top parity bits, at offsets **0,4,64,68**, because 68=64+4. A 69-position admissible pattern with apex 2 at cut 67 makes the cutoff 68 sharp against *every* prime wheel. Realization of that witness as consecutive primes is conditional on Dickson; the upper bound is unconditional.

This finishes the next raw cap after [cap ten, cut 46](https://github.com/eliottcassidy2000/math/commit/1522bd5151b2503e673068ded889bb233db75014) by removing height **2**, not just [height 4 at cut 28](https://github.com/eliottcassidy2000/math/commit/d5072aa2c1f2974c65b5a160aa416be0b171bfd7) and [height 3 at cut 51](https://github.com/eliottcassidy2000/math/commit/ee5d28b7178a4b6e03dd28db76392a3990b4dfce).

## One ancestral frontier, one arithmetic address

For a fixed wheel bound, a raw offset word is realizable modulo the wheel iff its offsets omit a residue at every selected prime. CRT joins the choices: the desired start is the negative of an omitted class at each prime. So store *one word*, not one record per possible translation. Record its current occupied residues at each prime. Extending it at either end adds exactly one point to those masks. The masks use a private coordinate origin for each word; translating that origin permutes residue classes and does not affect any check. A prime larger than the number of points cannot obstruct.

An apex >=2 requires a prefix or suffix with apex >=2. Induct on the length, starting with one-symbol words 2 through 5. Generate all legal right and left extensions of the previous hot words. For each word store two frontiers, the leftmost and rightmost entries at every depth. At a right attachment x the new right frontier starts at x and its next entry is the absolute difference between the newest entry and the old right frontier at the preceding depth. The leftward rule is symmetric. The opposite frontier is unchanged except for the final apex, which is appended. This computes the actual integer apex with no cap or sign approximations.

**No hash or duplicate ancestry needed.** Generate every qualifying right extension. Generate a qualifying left extension only when its prefix of length one less is cold: the penultimate left-frontier entry is exactly that prefix’s apex. If the prefix is hot, the full word already has a unique right-extension origin, and that origin is admissible because deletion preserves all residue omissions. If the prefix is cold, only the unique suffix origin can produce the word. This is an exact disjoint decomposition, not a heuristic pruning of hot histories.

## Exact counts and last word

All counts refer to literal normalized gap words, without residue multiplicity.

| Prime wheel through | Last hot width (gaps) | Words at that width | First binary cut |
|---|---:|---:|---:|
| 19 | 70 | 128 | 70 |
| 23 | 68 | 1,104 | 68 |
| 31 | 68 | 1,008 | 68 |
| All relevant primes | 68 | 1,008 | 68 |

For the all-prime check, on the last hot widths it suffices to test primes at most 69, since there are only 69 positions in a width-68 word. The 23-wheel run already excludes width 69; larger widths cannot be hot by the parent argument. The independent direct witness is

    23524043552125253545010545322423215042235123254553434345051040452310

Its 69 offsets span **536**, and ordinary differencing gives apex **2** at cut 67. For the primes from 2 through 67 the occupied counts are `2:1, 3:2, 5:4, 7:6, 11:10, 13:12, 17:16, 19:18, 23:22, 29:28, 31:29, 37:36, 41:37, 43:39, 47:40, 53:40, 59:45, 61:48, 67:44`; each is smaller than its prime. All larger primes are automatic. By the same Dickson–CRT argument as for cap ten, put a different auxiliary prime larger than the span on each skipped odd offset and force those positions composite. The desired offsets remain admissible on the resulting progression, so Dickson gives consecutive realization arbitrarily far out. This is not an unconditional consecutiveness claim.

The final counts with prime bound 23 at widths 64 through 69 are 8976, 4224, 2112, 3024, 1104, 0. With all relevant primes they are 6868, 3116, 1638, 2184, 1008, 0. The all-prime run also agrees with the independent masked JavaScript enumerator through width 31, where both produce 649,192 words. Repeating the compiled replay at gap cap 10 makes its previous cut-46 proof directly cross-checkable.

## Standalone replay

Compile with a C++17 compiler and optimization. Run `./a.out 5 69 1300000 23` for the main upper bound; change 23 to 127 for the all-prime check; use `5 71 1500000 19` for the 19-wheel count. The last argument is the wheel prime bound, not a bound on input primes. The third argument is a fail-stop count limit; it is not reached in these runs. Source spans are generated in memory; the proof does not depend on an external list of candidates.

```cpp
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>
#include <string>
using namespace std;
constexpr int N=128,B=4096;
constexpr array<int,17> PP={3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61};
constexpr array<int,13> QQ={67,71,73,79,83,89,97,101,103,107,109,113,127};
array<array<uint64_t,17>,2*B+1> bit;
array<uint64_t,17> full;
struct W{
 array<uint8_t,N> w,L,R;
 array<uint64_t,17> masks;
 int l,r;
};
string digits(const W &a,int n){string s;for(int i=0;i<n;i++)s+=char('0'+a.w[i]);return s;}
int main(int argc,char**argv){
 int H=argc>1?atoi(argv[1]):5, lim=argc>2?atoi(argv[2]):110;
 size_t cap=argc>3?atoll(argv[3]):3000000; int pmax=argc>4?atoi(argv[4]):127;
 for(int i=0;i<(int)PP.size();i++){
   int p=PP[i]; full[i]=(1ULL<<p)-1;
   for(int x=-B;x<=B;x++) bit[x+B][i]=1ULL<<((x%p+p)%p);
 }
 vector<W> A,C;
 for(int x=2;x<=H;x++){W z{};z.w[0]=z.L[0]=z.R[0]=x;z.l=0;z.r=2*(x+1);
   for(int k=0;k<(int)PP.size();k++)z.masks[k]=1ULL|bit[z.r+B][k];
   A.push_back(z);}
 cout<<"1 "<<A.size()<<endl;
 for(int len=1;len<lim&&!A.empty();len++){
  int n=len+1;C.clear();if(C.capacity()<A.size())C.reserve(A.size());
  auto add=[&](const W&z,int x,bool left){
   int val=x, d=2*(x+1), t=left?z.l-d:z.r+d;
   auto &F=left?z.L:z.R;
   for(int k=0;k<(int)PP.size()&&PP[k]<=min(n+1,pmax);k++)if((z.masks[k]|bit[t+B][k])==full[k])return;
   for(int k=0;k<len-1;k++)val=abs(val-F[k]);
   if(left&&val>=2)return; // this word already comes from its hot prefix by a right extension
   val=abs(val-F[len-1]);if(val<2)return;
   for(int p:QQ){if(p>min(n+1,pmax))break;
    uint64_t q[2]={1,0};int v=0,count=1;
    for(int j=0;j<n;j++){
     int y=left?(j==0?x:z.w[j-1]):(j==len?x:z.w[j]);
     v=(v+2*(y+1))%p;
     auto &chunk=q[v>>6];uint64_t mask=1ULL<<(v&63);
     if(!(chunk&mask)){chunk|=mask;if(++count==p)return;}
    }
   }
   W y;
   y.l=left?t:z.l;y.r=left?z.r:t;
   y.w=z.w; if(left){copy(z.w.begin(),z.w.begin()+len,y.w.begin()+1);y.w[0]=x;}else y.w[len]=x;
   if(left)y.R=z.R;else y.L=z.L;
   auto &a=left?y.L:y.R;auto &b=left?y.R:y.L;
   b[len]=val;val=x;a[0]=val;
   for(int i=0;i<len;i++){val=abs(val-F[i]);a[i+1]=val;}
   for(int k=0;k<(int)PP.size();k++)y.masks[k]=z.masks[k]|bit[t+B][k];
   C.push_back(y);
  };
  for(auto &z:A)for(int x=0;x<=H;x++){add(z,x,false);add(z,x,true);}
  cout<<n<<' '<<C.size()<<endl;
  if(C.empty()){cout<<"LAST "<<len<<' '<<A.size()<<' '<<digits(A[0],len)<<endl;break;}
  if(C.size()>cap){cout<<"LIMIT "<<n<<' '<<digits(C[0],n)<<endl;break;}
  A.swap(C);
 }
}
```

The actual primes can have larger gaps, so this advances the bounded-gap regime, not [the unrestricted Gilbreath conjecture](https://arxiv.org/html/2607.08712v1#S1.SS4).
