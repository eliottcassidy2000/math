# Circular Fibonacci seams: exact hidden-phase dimension and first cutoff

The [open Ferrers/Gilbreath split](https://github.com/eliottcassidy2000/math/commit/7c0fcb7b19d12193ebfa609d611fbfc116907003) exposes a cut phase through a binary submask footprint. On a circular binary strip, however, several cut footprints can cancel. Below, the loss depends on the **positions** of the cuts, not just how many they are or their order.

## Exact rule for any allowed cut set

On the N-cycle allow a binary tape to be complemented separately on each panel determined by a set C of allowed cuts. Put a 1 in the jump word w at exactly the cuts where the panel phases differ. Equivalently, w_i is the XOR of the two phases on either side of cut i. It is supported on C and has even total parity; conversely every such w integrates to a phase change unique up to global complement. The h-th additive difference read, h≥1, forgets this phase change iff the (h−1)-st cyclic binary difference of w vanishes. This follows because the first difference is the jump word, up to a cyclic shift.

Write N=Qm where Q=2^v and m is odd. Put t=min(h−1,Q−1). Every hidden w is a repetition m times of a length-Q word u. Indeed over F₂, the cyclic polynomial factorization is
```
1+X^N=(1+X^Q)(1+X^Q+⋯+X^((m−1)Q)),
```
and the second factor is coprime to 1+X because m is odd. It must divide w if a power of 1+X kills w. In the length-Q chart the remaining conditions are precisely that u be divisible by (1+X)^(Q−t): annihilation gives exponent Q−min(h−1,Q), while even parity supplies at least one factor. This is the familiar [repeated-root cyclic code](https://www.isiweb.ee.ethz.ch/papers/arch/gcasta-mass-inspec-1991-1.pdf#page=1), with a specified cut restriction.

A residue class r mod Q can support u only when **all m cuts in that class are allowed**. Let A contain these complete classes. To compute the hidden dimension R(Q,s,A), s=Q−t, of words supported on A and divisible by (1+X)^s, use:
- R(Q,0,A)=|A|; R(Q,s,A)=0 for s≥Q.
- For Q=2q let A₀,A₁ be the allowed addresses in the two halves, translated to 0,…,q−1. If s≥q, take R(q,s−q,A₀∩A₁).
- If 0<s<q, take |A₀∩A₁| + R(q,s,A₀∪A₁).

Proof: decompose u=u₀+X^q u₁=(u₀+u₁)+(1+X)^q u₁. At s≥q, the first term must vanish identically and the repeated half must carry the remaining exponent. At s<q, the sum must carry the exponent, and each common slot contributes one free choice of the summands. This computes **the exact number 2^R of indistinguishable phase changes up to global complement**, for any set of physical cut slots. In particular odd N has no hidden relative phase at any positive depth.

When all cuts are available and t>0, the smallest nonzero hidden change uses N/2^floor(log₂ t) cuts. For the unrestricted ideal on length Q, the s≥q case doubles Hamming weight. In the case 0<s<q the minimum is two, since weight one cannot have even parity and 1+X^q attains it. At s=0 the minimum is one. Iteration gives the formula, and repetition multiplies the weight by m.

## The 89→144 Fibonacci zoom

On a ring of Fibonacci length, start with a cut at 0, split the interval into its two predecessor Fibonacci lengths, and recurse on both children. Round 1 inserts the first interior cut; a unit interval does not split. At 89, after any number of rounds, all relative phases are visible. At the next size 144, Q=16 and m=9. Through round 7 there are no complete cut classes. Round 8 first completes exactly {0,5,7,11,12,13,15}. That set gives:

| Round | Hidden dimension at h=8 | Hidden dimension at h=9 |
|---:|---:|---:|
| 0–7 | 0 | 0 |
| 8 | 1 | 2 |
| 9 | 6 | 7 |
| 10, all cuts | 7 | 8 |

At round 8 the active complete pairs are (5,13) and (7,15), modulo 16. At h=9 either pair can be hidden independently, costing 18 physical cuts. At h=8 both pairs must be used, costing 36. Seven consecutive complete classes would hide **nothing** at either depth. Thus cardinality alone does not reproduce the threshold.

## Replay

```js
function R(Q,s,A) {
  if(s<=0)return A.filter(Boolean).length;
  if(s>=Q)return 0;
  const q=Q/2,L=A.slice(0,q),U=A.slice(q),B=L.map((v,i)=>v&&U[i]);
  return s>=q?R(q,s-q,B):B.filter(Boolean).length+R(q,s,L.map((v,i)=>v||U[i]));
}
const F=[0,1];for(let i=2;i<=12;i++)F.push(F[i-1]+F[i-2]);
const depth=[0];
function split(k,a,h){
  if(F[k]<2)return;
  const cut=a+F[k-1];
  depth[cut]=h; split(k-1,a,h+1); split(k-2,cut,h+1);
}
split(12,0,1);
const completed=Array.from({length:16},(_,r)=>
  Math.max(...Array.from({length:9},(_,j)=>depth[r+16*j])));
for(let step=0;step<=10;step++){
  const A=completed.map(q=>q<=step);
  console.log(step,R(16,9,A),R(16,8,A));
}
```

The recursion was independently checked by brute force for all allowed subsets and depths on Q=1,2,4,8 (2,122 cases). This is a finite cyclic 0/2-strip theorem, not a claim about the prime-started Gilbreath triangle or about infinite-tree Ramsey cutoffs.
