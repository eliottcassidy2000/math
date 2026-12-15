# A fractured basin can emit a permanent clean suffix exactly when its register has an adjacent clean pair

The [reflected-copy grammar](https://github.com/eliottcassidy2000/each-problem/commit/d59c779b4644f8d06170f8dac7574bc83f14fb7c) stores the entire right-edge basin in deficit order. The [bounded register](https://github.com/eliottcassidy2000/math/blob/1f2d825a1b034113f7f0054d0f79344796e3f056/research/gilbreath-hole-ledger-bounded-reflection-register.md) reads the last A+1 bits once the ceiling B is at least A and all future half-gap fold centers a are at most A. With 1 now meaning acceptance, put u_j equal to the current bit at distance j from the end of the ledger. One fold emits u_1,…,u_a and sends u_j to u_|j−a|. Here the future centers are **freely chosen** in {1,…,A}; no assumption of periodicity is needed for the lower bounds.

## Every emitted bit traces one nearest-neighbor step

Label the original register addresses 0,…,A. At the start of any future block let T be the composition of previous address folds F_a(j)=|j−a|, in their pullback order. Inside the block the emitted address sequence is T(1),…,T(a). Each F_a is 1-Lipschitz and maps adjacent integers to adjacent integers: the image difference is odd and at most one. T has the same property. Across a block boundary the next address is T(F_a(1))=T(a−1), whereas the last was T(a). This is another nearest-neighbor step. The implicit preceding address is 0, the end of the old ledger.

Consequently every emission of **two consecutive accepted bits** requires a truly adjacent accepted pair in the original register. Conversely, if u_b=u_(b+1)=1, drive once with a=b+1 and then repeat a=1 forever. The first fold brings that pair to register positions 1 and 0, and each subsequent unit fold swaps them. This emits only accepted bits from emission index max(1,b) onward, counting the first new slot as one. If b is the smallest index of any accepted pair, this settling index is optimal: a walk starting at address 0 cannot reach either endpoint of the first usable edge before step b.

The same argument works with arbitrary nonnegative costs c_j attached to the original bits, observing c_j each time address j is emitted. The **minimum achievable long-run average cost** is
```
min_(0≤b<A) (c_b+c_(b+1))/2.
```
Pair consecutive emitted positions for the universal lower bound; one driver followed by unit drivers attains the minimum. The corresponding maximum is also attained by picking a most expensive edge. With a binary hole cost this yields exactly the possible optimal values 0, 1/2, 1. In particular, a register with isolated accepted sites but no adjacent accepted pair cannot beat one hole in every two future slots.

## Full-register compression is a different clock

If the aim is to make *all* addresses depend on just two adjacent original addresses, rather than only the emitted tail, the sharp worst minimum is ceil(log₂ A) folds (A≥1). In reverse composition order the image interval starts at [0,A]. Folding an interval of integer diameter w has image diameter at least ceil(w/2), regardless of its position. To attain the bound while preserving [0,w] at each step, fold at a=ceil(w/2), giving exactly [0,ceil(w/2)]. Reverse the resulting list of centers for the physical driver order. Opposite parities cannot merge, so two is the minimal final size. This prices address compression, not just repair of the emitted suffix.

## Even the two largest consecutive centers attain every asymptotic edge cost

For A≥2 allow only A−1 and A. A physical pair (A−1,A) gives the pullback T=F_(A−1)∘F_A, which is exactly |x−1| on [0,A]. The independent [restricted-reset analysis](https://github.com/eliottcassidy2000/math/blob/75bfb36a16860bd5443a736f5d890d3e1138a3bf/research/weil-gilbreath-bounded-fold-address-gcd.md) gives the sharp reset of 2A−3 centers for this alphabet. Explicitly T^(A−2)∘F_(A−1) maps [0,A] onto {0,1}.

To **choose which** source pair survives, prepend (A−1,A) repeated A−1−b times, then a single A, then use the reset. The overall pullback applies T^(A−1−b)∘F_A to the reset image {0,1}, giving {b,b+1}. The whole register now depends on the chosen pair and still separates parity. Every later emitted address alternates between that pair, regardless of the subsequent bounded choices: the image cannot grow, while the nearest-neighbor walk cannot stay on one address. Thus the unrestricted optimum asymptotic cost is attained even by two consecutive large centers, although the earlier most rapid settling-index formula was for the full alphabet. The sharp unrestricted midpoint count was also obtained independently in the [reset-word note](https://github.com/eliottcassidy2000/each-problem/commit/336bf563f5d970a9b706e7f3589521355aa8c2b0).

**Replay.** Append an artificial center 20 to the omit-23 reverse half-edge list (2,3,3,4,1), so the ceiling is 34. With bound A=8 the first adjacent accepted pair is at register addresses 6 and 7. The driver 7,1,1,… emits five holes and then only accepted slots, and no admissible driver can start the permanent clean suffix earlier. The check also tests all eligible pair addresses and the exact halving construction up to A=128.

**Archive routes.** The bounded reflection register keeps the named positions, not just counts. The [cooled prefix Rule 90 clock](https://github.com/eliottcassidy2000/math/blob/0ff511455718070268ae04dabb96451a784c85cf/research/gilbreath-cooled-prefix-dyadic-period-and-rule90-time.md) has a separate nonexpansive action on heights; this argument uses parity-preserving steps of composed address maps instead. The [metric chart seam](https://github.com/eliottcassidy2000/abstract-structures/blob/334667a4129076e198ceaa2043a9a281e0f4e5f0/abstract-concepts/finite-transfer-cost-separability-and-seam-matching.md) similarly requires compatible named endpoints rather than independent marginal minima. None of this lets us choose the next consecutive prime gap or shows that its driven ledger avoids holes.

```js
const fold=(v,a)=>v.map((_,j)=>v[Math.abs(j-a)]);
function emit(A,word){
 let v=Array.from({length:A+1},(_,j)=>j),ret=[];
 for(const a of word){ret.push(...v.slice(1,a+1));v=fold(v,a);}
 return {ret,v};
}
function build(edges){
 let b=1,S=new Set([0,1]);
 for(const a of edges){S=new Set([...S].flatMap(x=>x<=a?[a+x,a-x]:[a+x]));b+=a;}
 // distance from end of deficit ledger equals the accepted half-gap itself
 return {b,S};
}
for(let A=1;A<=128;A++){
 let w=A,L=[];
 while(w>1){const a=Math.ceil(w/2);L.push(a);w=a;}
 if(L.length!==Math.ceil(Math.log2(A)))throw Error("reset length");
 const z=emit(A,L.reverse()).v;
 if(Math.min(...z)!==0||Math.max(...z)!==1)throw Error("reset image");
 for(let b=0;b<A;b++){
  const seq=emit(A,[b+1,1,1,1,1]).ret;
  if(seq.some((x,i)=>x>i+1||i&&Math.abs(x-seq[i-1])!==1)||
     seq.slice(b+1).some((x,i)=>x!==b+i%2))throw Error("address walk");
 }
}
const ex=build([2,3,3,4,1,20]),A=8;
const reg=Array.from({length:A+1},(_,j)=>Number(ex.S.has(j)));
const start=reg.findIndex((v,j)=>v&&reg[j+1]);
if(ex.b!==34||start!==6)throw Error(JSON.stringify([ex.b,reg,start]));
if(emit(8,[7,1,1,1]).ret.map(j=>reg[j]).join("")!=="0000011111")throw Error("fixture");

for(let A=2;A<=32;A++)for(let b=0;b<A;b++){
 const pair=n=>Array.from({length:n},()=>[A-1,A]).flat();
 const word=[...pair(A-1-b),A,...pair(A-2),A-1];
 const v=emit(A,word).v;
 if(Math.min(...v)!==b||Math.max(...v)!==b+1||v.some((x,i)=>x!==v[i%2]))throw Error("large-center steering");
}
```
