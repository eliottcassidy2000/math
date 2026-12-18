# Distinguishing the depth-118 step-30 and step-210 launches with faulty mod-4 reads

The [parity-matched prefix calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/b52153bda1848b908ba6766bd7cd76db05dc9c39/abstract-concepts/gilbreath-depth118-step30-step210-parity-matched-prefix-budget.md) compares the loss in the old giant on the subtraction chart. Stay in its range and take the first half-gap f at least the rail half-step a. Then cumulative loss at prefix k is L_k=kf−(k−1)a. Keep k named and read its residue modulo four. The question is to identify the rail (a=15 or a=105), not f.

With any of the first six prefixes available and no reread, the optimal budgets are:

| Faults in returned residues | Fixed | Adaptive |
|---|---:|---:|
| None | 1 | 1 |
| One known erasure | 3 | 3 |
| One arbitrary wrong residue | 5 | 5 |
| One wrong residue and one known erasure | impossible | impossible |

The outcomes are for unknown f mod 4. If its parity is known as extra side information, use 1, 2, or 3 even-index reads for the first three cases respectively. This changes the read problem, not the tape or the prime wheel.

## An exact general collision law

For two half-steps a,a+δ, with v₂(δ)=t, the first possible distinguishing coefficient precision is 2^(t+1): at lower precision the same f makes the words equal. At this first precision, let d be the difference of the two first half-gaps. The k-th reads collide exactly when
```
v₂(k)+v₂(d−δ)=t.
```
Take the valuation of zero as infinity. Indeed the difference equals k(d−δ)+δ and cancellation at that precision is equivalent to both terms having valuation t, since all odd residues coincide mod 2. Thus indices divisible by 2^(t+1) never collide, and an adversarial offset can hide exactly one of the classes v₂(k)=0,...,t. For a fixed set of named reads with n members, the minimum cross-rail Hamming distance is n minus the largest occupancy of any of those valuation classes, assuming full freedom of the offset modulo 2^(t+1).

For δ=90, t=1, the unsafe classes on k=1,...,6 are {1,3,5} and {2,6}; the universally safe query is k=4. Requiring cross-rail distance D is equivalent to asking for at least D reads outside each unsafe class. As their complements intersect only at 4, the fixed lower bound is 2D−1, reached by {4}, {1,2,4}, {1,2,3,4,6} at distances 1,2,3. Distance four is unavailable. Within the named offset bank there really are representatives of all first-gap residues, in order f=0,1,2,3 mod4: step 30 starts at 2000,306,3876,950, and step 210 at 912,210,492,702. The cumulative absolute loss at these representatives is far below the giant. Thus the modular adversary is not relying on an excluded initial address, although this bank is not claimed to give actual consecutive primes.

## Adaptive lower-bound replay

A state records the candidate masks using zero or one wrong return on the current branch, the used-prefix mask, and the remaining known erasure budget. It only needs to identify which rail remains. Recursing over the six possible next queries tests the entire finite game.
```js
const C=Array.from({length:6},(_,j)=>Array.from({length:4},(_,r)=>{
 let z=0;
 for(let i=0;i<8;i++)
  if(((j+1)*(i%4)-j*(i<4?15:105)+4000)%4===r)z|=1<<i;
 return z;
}));
function possible(lie,erases,N){
 const seen=new Map();
 function go(U,A,B,S,k){
  if(!((A|B)&15)||!((A|B)&240))return true;
  if(!k)return false;
  const key=[U,A,B,S,k].join();
  if(seen.has(key))return seen.get(key);
  let yes=false;
  for(let i=0;i<6&&!yes;i++)if(!(U>>i&1)){
   const V=U|1<<i;
   yes=C[i].every(c=>go(V,A&c,(B&c)|(lie?A&~c:0),S,k-1))
       &&(!S||go(V,A,B,0,k-1));
  }
  seen.set(key,yes);return yes;
 }
 return go(0,255,0,erases,N);
}
if(!possible(0,0,1)||possible(0,1,2)||!possible(0,1,3)||
   possible(1,0,4)||!possible(1,0,5)||possible(1,1,6))
 throw Error("fault budget");
```

The different [same-parity deep-driver test](./gilbreath-depth118-step30-step210-identical-parity-integer-first-budget.md) reads the terminal height, while the [signed-fold calculation](./gilbreath-depth118-first-scaled-signed-fold.md) asks where a subtraction chart ceases to apply. The present theorem is about naming one of the two rails before that fold, not about the prime leading wall.
