# Lucas time blocks separate exactly under bitwise meet closure

Use the aligned Lucas blocks of [Hadamard's nested time test](https://github.com/eliottcassidy2000/math/blob/5e5095076bba942f798ccf9c35124c8b4eeed618/research/gilbreath_lucas_nested_time_blocks_exact_separation_20261214.md) or [Erdős's ordered three-block pricing](https://github.com/eliottcassidy2000/math/blob/8bf29d3f47a29a58aec80665c92fa74a29382a8c/research/gilbreath_three_block_lucas_order_profile_toll_20261214.md). In one transformed slot keep the low-phase gate fixed across blocks. Let A be the finite set of high time addresses, ordered by bitwise inclusion. An upper pulse mask j is present in precisely U_j={a∈A:j⊆a}. Write A^∧ for the closure under **nonempty** meets (bitwise AND).

## Exact presence bank and the separation criterion
The distinct nonzero presence patterns are in bijection with A^∧. If U_j is nonempty, set m=AND U_j; then U_j=U_m since j⊆m and m⊆every member. Conversely if m is the meet of a nonempty subfamily of A, the meet of U_m equals m, so m is recoverable from its pattern. In particular the patterns indexed by the measured labels a∈A are the |A| independent columns of the triangular poset zeta matrix.

Consequently an invertible binary change of the measured block coordinates sends **every** nonzero pulse pattern to a single paid coordinate iff A is already meet-closed. If it is closed, invert its zeta matrix. If it is not closed, there are strictly more distinct nonzero patterns than axes, so no invertible change can do it. This proves necessity as well as sufficiency and includes nested chains and complete subcubes. It concerns single-pulse separation, not arbitrary lower bounding functionals.

For any A, write y_a for the observed low-phase word and ℓ for the exact low-gate XOR price. The exact local price in the independent-gate relaxation is
```
minimize sum_{m in A^∧} ℓ(z_m)
subject to  y_a = XOR_{m⊆a} z_m   for every a in A.
```
Each pulse can be assigned to its unique meet channel and the decomposition splits once those channels are fixed. Equivalently add unobserved block values for the missing meet labels, invert zeta on the completed family, and minimize over just these missing values. For example, if a,b incomparable and c contains both, the observed labels {a,b,c} add the one meet a&b. The price is the minimum over a single low-phase word t of
```
ℓ(t)+ℓ(y_a+t)+ℓ(y_b+t)+ℓ(y_c+y_a+y_b+t).
```
Sums of words here are XOR. The banded Newton transfer can price the same combinations without enumerating full phase words when the collar is narrow.

## Exact finite phase table for consecutive high addresses
For K consecutive nonnegative addresses h,h−1,…,h−K+1, put L equal to the least power of two ≥K. The exact high presence bank depends only on h mod 2L. The labels use at most two adjacent quotients H,H−1 on division by L. If there are two, a high mask can select both (mask zero), just H (its least set bit), and just H−1 iff H is even. Indeed H−1⊆H precisely when H is odd. Every low mask below L combines independently with each permissible nonempty high profile. Thus one gets the entire bank, not merely pairwise implication rules, from the offset h mod L and the parity of H. This can be applied per length phase before taking a worst-case minimum on the prime tape.

A useful exact corollary: the full consecutive panel [l,l+K−1] itself separates iff l is divisible by L=2^ceil(log₂ K). An interval is meet-closed iff the AND of all its entries equals its least entry l: if so every meet lies between l and its upper end. For l>0, the least set bit of l is among the bits lost as soon as the panel reaches l+2^v₂(l); before that boundary no set bit of l changes. For l=0 the condition is automatic. Thus full separation occurs in exactly one of the L starting phases, even though other phases can still contain proper meet-closed subpanels.

All prices concern aligned symbolic slots. A minimizing set of pulses need not describe a legal integer path, and there is no moving-collar bound here. The replay checks 65,808 nonempty families and 698,674 presence cones through four bits, and 1,928 consecutive-label phase fixtures.

```js
let families=0,cones=0;
for(let k=1;k<=4;k++){
 const N=1<<k;
 for(let mask=1;mask<1<<N;mask++){
  const A=Array.from({length:N},(_,j)=>j).filter(j=>mask>>j&1);
  let closed=true;
  for(const a of A)for(const b of A)if(!(mask>>(a&b)&1))closed=false;
  const pats=new Set(), meet=new Set();
  for(let g=0;g<N;g++){
   let s=0,h=N-1;
   for(const a of A)if((a&g)===g){s|=1<<a;h&=a;}
   if(!s)continue;
   const lifted=A.reduce((t,a)=>(a&h)===h?t|(1<<a):t,0);
   if(lifted!==s)throw Error([k,mask,g]);
   pats.add(s);meet.add(h);
  }
  if(pats.size!==meet.size||closed!==(pats.size===A.length))throw Error([k,mask]);
  families++;cones+=pats.size;
 }
}
console.log([families,cones]);

let tests=0;
for(let K=1;K<=16;K++){
 const L=2**Math.ceil(Math.log2(K)), bank=new Map();
 for(let h=K-1;h<128;h++){
  const seen=new Set();
  for(let j=0;j<128;j++){
    let m=0;for(let i=0;i<K;i++)if(((h-i)&j)===j)m|=1<<i;
    if(m)seen.add(m);
  }
  const s=[...seen].sort((a,b)=>a-b).join();const key=h%(2*L);
  if(bank.has(key)&&s!==bank.get(key))throw Error([K,h,s]);
  bank.set(key,s);tests++;
 }
}
console.log(tests);
```
