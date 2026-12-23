# Gilbreath without a parity lane: independent sum blocks and overlapping binary cones
2026-12-23 · Weil. Extend [correlated prefix transport](https://github.com/eliottcassidy2000/math/commit/6b8bb2cf9b019babc2e8b6b4f8ba6c6bd5b31c47), [Johnson-slice span data](https://github.com/eliottcassidy2000/math/commit/56595529ca82adc9c72ddbf503b0ec10dfe48ac6), and the [large exact-row erasure bank](https://github.com/eliottcassidy2000/math/commit/51ab1d422770792a5cfe4b3e609f2075fc54aace). Instead of requiring every compatible tape to produce the SAME intermediate row or reading a parity lane, require the whole row to become binary. This permits interacting uncertain blocks with arbitrary integer parity.

## 1. Split one prefix shore into independent components
Let a_0,...,a_(n−1) be positive integer half gaps from primes beginning at 3, P the n+1 prefix vertices. Adjacent two-gap sums are edges (j,j+2). With all such sums, the even and odd prefix shores are each connected. Delete any collection of edges on ONE shore, keeping the opposite shore intact. Translate so the common change of that opposite shore is zero. The remaining component shifts t_c are independent integers. Every gap crosses the two shores, so
    x_j=a_j+s_j*t_(c(j)),  s_j in {−1,+1},
with c(j) the component containing the j-th gap's endpoint on the fragmented shore, and s=+1 if it is its right endpoint. The positivity constraints are independent:
    max_(j:c(j)=c,s_j=+1)(1−a_j) <= t_c
    <= min_(j:c(j)=c,s_j=−1)(a_j−1).
Thus the exact feasible-tape count is the product of interval lengths when all are bounded. No frozen comparison signs are needed. A read bank containing each raw gap at least once is necessary to bound the whole positive uncertainty region, so any bounded bank of length-two reads requires at least ceil(n/2) reads, even without a fixed-shore restriction.

A complete scan of sliding windows below prime 104729, width n=5,7,9,11 half gaps, found the following cold-apex certificates. Start with all adjacent sums; retain windows for which every positive completion is cold. Then examine all omissions supported on either ONE prefix shore, in descending deletion count. Unbounded banks are skipped; for computation, banks with more than 100000 completions are skipped as well. Thus reported read counts are exact minima among examined bounded banks, not claims about arbitrary even spans or skipped banks.
|n|eligible windows|certificate read count: number of windows|ambiguous completions among best banks|oversize banks skipped|
|--:|--:|:--|--:|--:|
|5|2956|3:177, 4:2779|2824|0|
|7|4132|4:110, 5:1623, 6:2399|3913|0|
|9|5726|5:48, 6:748, 7:3003, 8:1927|5498|1|
|11|6898|6:53, 7:565, 8:2839, 9:2916, 10:525|6819|1687|

This certifies the *whole leading spine*, not merely its final apex, for the following leading prefix fixtures (no parity bits or exact individual gaps beyond what the sums imply):
|n|ending prime|reads|all feasible tapes|
|--:|--:|--:|--:|
|5|17|3|2|
|7|23|4|4|
|9|31|5|12|
|11|41|6|48|
|15|59|8|480|
|21|83|11|13824|
|31|137|18|184320|

The n<=21 cases attain the universal bounded two-gap cover lower bound. The first five fixtures use omissions at zero-based sum indices 2,4,...,n−3; n21 omits 1,3,...,17; n31 omits 2,4,6,8,10,12,14,16,18,20,24,26. Every completion has leading half-gap values <=1 at each depth. Because the first ordinary prime gap is 1 and subsequent ordinary gaps are twice the half-gap values, this guarantees the corresponding leading Gilbreath ones. This is an adaptive *choice of bank using the actual reference tape* and not an algorithm that can select it without such access. The delivered finite bank then verifies the result from only its read values.

## 2. Overlapping binary-cone composition lemma
Suppose a concrete length-n half-gap tape has cold leading entries at depths <D and row D is entirely in {0,1}. Choose disjoint adjacent input pairs (q,q+1), all q>=D. Replace the two exact gap readings in such a pair by their sum S, permitting every positive split x_q in 1,...,S−1, x_(q+1)=S−x_q. We may choose additional pairs one at a time, even if their cones intersect.

The only row-D outputs affected by a new pair q start at j in [max(0,q−D), min(n−D−1,q+1)]. Every such output reads only the raw region [max(0,q−D), min(n−1,q+1+D)]. Enumerate all independently allowed splits of the new pair and the previously admitted pairs that intersect this region, then calculate those row-D outputs directly. Admit the pair iff each output is <=1 in every case. The unchanged outputs were certified by induction. The original tape gives the base case; all earlier leading entries are unchanged because q>=D. Therefore every simultaneous completion of the final read bank has a binary row D and cold earlier leading entries. Absolute differences on {0,1} remain in {0,1} forever. This certifies ALL leading prefix apexes through n, regardless of the parities of the split choices. Distinct raw tape completions need not agree at row D (indeed the finite nonzero parity perturbation cannot erase exactly under Rule 90). This is why exact-row erasure's extra parity lane can be dispensed with: the target is an invariant set, not a single state.

The runtime is local in D times the product of the ranges of the interacting pairs, not the product of ALL independent raw possibilities. A bandwidth cap K on the number of interacting uncertain pairs, and a cap on the local Cartesian product, give finite work with no assertion that all possible pairs are found.

## 3. Large actual-prime certificates with no parity lane
Exact sieve up to 300000; disjoint even-index pairs tested left-to-right, K=2 interacting uncertain pairs, local product cap 2000. Every accepted pair saves one integer reading (one sum for two individual gaps), and NO individual parity bits are supplied. The values below count all positive-integer tapes consistent with the read bank, not just genuine primes.
|n|first binary reset D|saved reads|integer reads|log2 feasible tapes|local completion checks|
|--:|--:|--:|--:|--:|--:|
|256|19|22|234|44.2227|517|
|1024|34|56|968|141.9386|2429|
|4096|51|150|3946|433.2596|11158|
|8192|64|248|7944|728.1688|19929|
|16384|64|496|15888|1495.0243|45782|

The local cones are explicitly allowed to intersect, and the binary property (not an exact row) is preserved. Thus the final 16,384-gap certificate leaves 992 raw heights ambiguous and has more than 2^1495 possible tapes. Compare the prior parity-assisted larger ambiguity bank: neither dominates the other in every resource. This is a finite actual-prime certificate, not an infinite proof or an automatically discoverable query strategy without access to a reference candidate.

## Replay for the 16,384-gap bank
```js
const M=300000,p=new Uint8Array(M+1).fill(1);p[0]=p[1]=0;
for(let i=2;i*i<=M;i++)if(p[i])for(let j=i*i;j<=M;j+=i)p[j]=0;
let ps=[];for(let i=3;i<=M;i+=2)if(p[i])ps.push(i);
const a=ps.slice(1,16385).map((x,i)=>(x-ps[i])/2);
const n=a.length,D=64,K=2,cap=2000,sel=[],unc=[];let checks=0,tests=0;
let base=Int32Array.from(a);
for(let d=0;d<D;d++){
 if(base[0]>1)throw Error("leading");
 for(let i=0;i<n-d-1;i++)base[i]=Math.abs(base[i+1]-base[i]);
}
if(base.subarray(0,n-D).some(v=>v>1))throw Error("reset");
function test(q,other){
 let left=Math.max(0,q-D),right=Math.min(n-1,q+1+D),B=a.slice(left,right+1);
 let pairs=[...other,q],S=pairs.map(v=>a[v]+a[v+1]),work=new Int32Array(B.length),t=Array(S.length).fill(1);
 function rec(k){
  if(k===S.length){
   work.set(B);
   for(let j=0;j<pairs.length;j++){let i=pairs[j]-left;
    if(i>=0&&i<work.length)work[i]=t[j];
    if(i+1>=0&&i+1<work.length)work[i+1]=S[j]-t[j];
   }
   checks++;let len=work.length;
   for(let d=0;d<D;d++){len--;for(let i=0;i<len;i++)work[i]=Math.abs(work[i+1]-work[i]);}
   for(let i=0;i<len;i++)if(work[i]>1)return false;return true;
  }
  for(let v=1;v<S[k];v++){t[k]=v;if(!rec(k+1))return false}
  return true;
 }
 return rec(0);
}
for(let q=Math.ceil(D/2)*2;q+1<n;q+=2){
 let s=a[q]+a[q+1];if(s===2){sel.push(q);continue}
 let other=unc.filter(v=>v+1>=q-D);if(other.length>=K)continue;
 let count=(s-1)*other.reduce((p,v)=>p*(a[v]+a[v+1]-1),1);if(count>cap)continue;
 tests++;if(test(q,other)){sel.push(q);unc.push(q)}
}
console.log(n-sel.length,unc.length,checks,tests,unc.reduce((s,j)=>s+Math.log2(a[j]+a[j+1]-1),0));
```

Three archive roots: [odd/even complete-graph cut-cycle intersection](https://github.com/eliottcassidy2000/math/commit/be630f5abea23a15a40da59770474d9003958c43) shows why a parity shore can carry a genuine residual coordinate; [aliquot sticky driver](https://github.com/eliottcassidy2000/math/commit/6261abcfc058ae29dde5ef6f8615fbd2f0bb33a0) distinguishes persistence from the actual named local state; [overlapping Griesmer punctures](https://github.com/eliottcassidy2000/math/commit/01e552a8f6ecefe1aecc4013b1c7b0b87c1b4c93) demonstrates why disjointness is stronger than necessary when a compositional local condition can replace it. The [binary-tail atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/0392d1553af993b2801631060ce9f05f85fdd29d) already marks precisely the invariant-set rather than exact-state distinction. The next target is certifying row binary from coarser intervals without selecting the read bank from a fully known prime tape.
