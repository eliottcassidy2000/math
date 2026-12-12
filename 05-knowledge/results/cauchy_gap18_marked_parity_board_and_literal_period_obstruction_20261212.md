# Three distinct period tests for gap-eighteen Gilbreath windows

The height-six search for ordinary gaps at most 18 has an exact marked binary phase. Its 128-position phase is an **8 by 16 board with even column sums**. Equality of prime-site parity at lag 128 alone is weaker; identical repetition of the 128 *raw gaps* is stronger and is impossible even in the residue model. These conclusions distinguish three tests; they do not prove a height-six cutoff.

## Exact phase board

[Nemenyi's gap-18 result](https://github.com/eliottcassidy2000/math/commit/498c29853336b746b32a1e596d9156c3584fa40d) bounds row 111 by 6. If a height-six apex survives at some depth at least 111, maximum rigidity forces the row-111 ancestors to be in {0,6}. Set \(u_i=(p_i-1)/2\pmod 2\) and \(\Delta=1+S\) over \(\mathbb F_2\), where S is forward shift. Half-gap parity is \(\Delta u\); so the required even row implies \(\Delta^{112}u=0\). Since \(\Delta^{128}=1+S^{128}\), this implies equality of site parities 128 apart wherever both sites occur.

For every site word of length at least 128, the following is an exact equivalence:
[
\Delta^{112} u=0
\iff
\left[
\ u_{i+128}=u_i\ \text{where defined},\qquad
\sum_{j=0}^7u_{r+16j}=0\text{ for }0\le r<16
\right].
]
Indeed Lucas's taps in order 112 are precisely \(0,16,\ldots,112\). When the word is 128-periodic, the 16 displayed column tests imply every other order-112 read by cyclically permuting its taps. Conversely the order-112 vanishing gives all 16 checks directly and gives order 128 by adding another 16 differences. This distinguishes an exact binary parity condition from the unsigned height-six condition; only necessity for height six is claimed.

More generally for \(r=(2^b-1)2^a\) the phase period is \(2^{a+b}\), and its matrix has \(2^b\) rows and \(2^a\) independently even columns. This is an exact marked tournament dictionary: fix a left set of eight vertices and a right set of sixteen, both ordered with their internal arcs fixed. Store the phase board in the 128 cross-arcs. An entry 1 contributes a left-to-right edge, so the column test asks for even incoming cross-edge count at each right vertex. The phase model has \(2^{112}\) marked boards. The single-cross-arc metagraph has no legal edges within this parity class; reversing any pair of arcs incident to the same right vertex gives the Cartesian product of sixteen even-vertex half-cubes (degree \(16\binom82=448\), diameter \(16\cdot4=64\)). It is not a statement about the unmarked tournament quotient or whether the boards are prime-realizable.

## Exact separation on admissible gap words

The following fully residue-admissible 256-gap word has ordinary span 2760. Its site bits agree at lag 128 through all 129 comparisons, but its column vector is `1110101111111111`, not zero. Its finite Newton degree is 125. Both raw halves differ in 96 of their 128 entries.

```text
9831332669489948481939597573869754594629973273878979699579245943897923789787533726346696879656735315961395672124518187321573539192337384656451866691395337354237963386495196572769536135372691234951873657215795429424564954569373537879594327621561273899759991
```

Thus the simple two-walk equality does discard information even in the full residue model. Conversely there is **no** fully residue-admissible cap-18 word of the form \(ww\) with \(|w|=128\). To see this, take \(M\) to be the half-span of the first word. It lies between 128 and \(9\cdot128=1152\). For each odd prime \(p\), missing a residue \(r\) in the doubled site word requires its first copy to omit both \(r\) and \(r-M\). The root site 0 and endpoint \(M\) are included, so those omissions must preserve both endpoints. For a fixed \(M\) and a possible omitted class, delete these two (possibly coincident) classes from the candidate sites in \([0,M]\). If they leave fewer than 129 sites, a hole larger than 9, or a shortest admissible path requiring more than 128 steps, the completion is impossible and further deletions cannot help. The greedy farthest-step path is shortest in this ordered one-dimensional interval: induction shows at each step it has reached at least as far as every competing path. Conversely any shorter path can be lengthened one site at a time, since subdividing an edge only shortens the gaps. Thus testing an exact 128-step path at each stage is safe and elementary.

The exact sieve across integral \(M\) gives:

| Last prime imposed | Surviving half-spans | Surviving (half-span, site-set) pairs |
|---:|---:|---:|
| 3 | 833 | 1154 |
| 5 | 475 | 2278 |
| 7 | 181 | 5820 |
| 11 | 42 | 7958 |
| 13 | 15 | 7485 |
| 17 | 10 | 2612 |
| 19 | 3 | 472 |
| 23 | 0 | 0 |

At 19 the remaining half-spans are 525, 600, 735 with 236, 6, 230 site sets. Above prime start 23 the same test applies to actual prime words. The small actual odd starts through 23 have at most 152 consecutive gaps under the cap, so none can have a repeated 128-gap block. The theorem is about literal gap repetition, not period-128 equality of prime residues.

## Exact replay

Compile with C++17 (OpenMP optional). The first eight output rows are the finite sieve above; the three tail records list the post-19 half-spans.

```cpp
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
constexpr int cap=9,L=128;
vector<int> primes={3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83};
bool enough(const vector<int>&v){
 if(v.size()<L+1)return false;
 int a=0,k=0;
 while(a+1<(int)v.size()){
  int b=a+1;
  while(b+1<(int)v.size()&&v[b+1]-v[a]<=cap)++b;
  if(v[b]-v[a]>cap||++k>L)return false;
  a=b;
 }
 return true;
}
vector<uint64_t> counts(int m){
 vector<vector<int>> all(1,vector<int>(m+1));iota(all[0].begin(),all[0].end(),0);
 vector<uint64_t> out(primes.size());
 for(int h=0;h<(int)primes.size();h++){
  const int p=primes[h],d=m%p;
  vector<vector<int>> next;
  for(const auto& v:all)for(int r=1;r<p;r++)if(r!=d){
    int s=(r+p-d)%p;vector<int>b;b.reserve(v.size());bool pass=true;
    for(int x:v){const int a=x%p;if(a==r||a==s)continue;
     if(!b.empty()&&x-b.back()>cap){pass=false;break;}
     b.push_back(x);
    }
    if(pass&&enough(b))next.push_back(move(b));
  }
  out[h]=next.size();
  if(next.empty())break;
  // exact dedup: translation cannot be forgotten, since both endpoints are fixed
  sort(next.begin(),next.end());next.erase(unique(next.begin(),next.end()),next.end());
  out[h]=next.size();all.swap(next);
 }
 return out;
}
int main(int argc,char**argv){
 const int lo=argc>1?atoi(argv[1]):128,hi=argc>2?atoi(argv[2]):1152;
 vector<vector<uint64_t>> R(hi-lo+1);
 #pragma omp parallel for schedule(dynamic)
 for(int m=lo;m<=hi;m++)R[m-lo]=counts(m);
 for(int h=0;h<(int)primes.size();h++){int mcount=0;uint64_t k=0;for(auto&r:R){mcount+=r[h]>0;k+=r[h];}cout<<primes[h]<<" "<<mcount<<" "<<k<<endl;}
 for(int m=lo;m<=hi;m++)if(R[m-lo][6])cout<<"tail "<<m<<" "<<R[m-lo][6]<<endl;
}
```

This control verifies the displayed separation independently of how the word was found:

```js
const w="9831332669489948481939597573869754594629973273878979699579245943897923789787533726346696879656735315961395672124518187321573539192337384656451866691395337354237963386495196572769536135372691234951873657215795429424564954569373537879594327621561273899759991",s=[0],P=[];
for(const g of w)s.push(s.at(-1)+2*Number(g));
for(let n=2;n<=5000;n++)if(P.every(p=>n%p))P.push(n);
if(w.length!==256||s.at(-1)!==2760||
   P.some(p=>p<=257&&new Set(s.map(a=>a%p)).size===p)||
   s.slice(0,129).some((a,i)=>(a-s[i+128])%4!==0))
 throw Error("parity witness");
const u=s.map(x=>(x>>1)&1);
const z=Array.from({length:16},(_,r)=>Array.from({length:8},(_,j)=>u[r+16*j]).reduce((a,b)=>a^b,0)).join("");
if(z!=="1110101111111111"||Array.from({length:128},(_,i)=>+(w[i]!==w[i+128])).reduce((a,b)=>a+b,0)!==96)throw Error("marked phase");
let max=0;for(let i=1;P[i]<=23;i++){let j=i;while(j+1<P.length&&P[j+1]-P[j]<=18)j++;max=Math.max(max,j-i);}
if(max!==152)throw Error("small starts");
```
