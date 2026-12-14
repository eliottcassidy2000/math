# A primorial bound for the longest same-sign blocks in a periodic cold word

The [finite wheel certificate through 59](https://github.com/eliottcassidy2000/math/blob/4773c2af2febea3349edd3a8dd0f564b0e702153/research/ramanujan_gilbreath_periodic_drift_primorial59.md) forces a very large divisor of the drift of any mixed repeating word. There is also a different, unbounded-prime constraint that depends on **where the turns are**, not just on the fixed wheel. It rules out mixed nonzero-drift periods with a very sparse minority sign.

Let a periodic word of full gap changes ±2 have length ℓ and full net drift d≠0. Suppose all of its repetitions are wheel-admissible. For a sign σ∈{+1,−1}, write Rσ for the longest cyclic string of that sign and mσ for the number of occurrences of the opposite sign. Write P_odd(t) for the product of odd primes at most t. Then
```
P_odd(Rσ+2) divides d · mσ.
P_odd(min(R+,R−)+2) divides d.
Every odd prime divisor of ℓ divides both sign counts.
```
More locally, for each p involved a failure is witnessed within p periods, by a composite if all labels exceed p. This is not a bound on nonperiodic runs.

Two consequences:

1. If m is the minority count, then for any unbounded family of such periods,
   `m ≥ (1/2−o(1)) ℓ/log ℓ`. Rounding individual residues or simply bounding the total drift does not give this sign-balance constraint.
2. One minority sign is impossible at **any** mixed positive or negative nonzero-drift period length. An odd prime divisor of ℓ would already veto the word, so ℓ would have to be a power of two. An odd prime divisor p of ℓ−1 then divides neither d=±2(ℓ−2) nor m=1, and p≤ℓ−1≤Rσ+2. This vetoes that case too.

## Why the longer blocks force larger primes into the product

Let L_k denote the integer labels of the repeated gap pattern (the initial gap is arbitrary) and S=L_ℓ−L_0. Then
```
L_(k+ℓ) − L_k = S + dk.
```
If p divides ℓ but not d, at the phases i=0,…,ℓ−1 the step across periods is S+di modulo p; some phase has nonzero step and fills the wheel. This proves the period-divisor assertion since d=2σ(ℓ−2mσ) for each σ.

Now let p divide neither d nor ℓ and put a=d/(2ℓ) in F_p. Subtract H(k)=a k²+bk, with b chosen so that H(k+ℓ)−H(k)=S+dk. The remainder C_k is periodic modulo p with period ℓ. For each phase i, a block of p periods visits the full image
```
C_i − b²/(4a) + aQ,
```
where Q is the set of squares including zero; this is the [same-orientation phase representation](https://github.com/eliottcassidy2000/math/blob/cf66f7b23fb4b507d0a953dbe0f565e5f634fdd9/research/gilbreath_periodic_sign_drift_mod35_veto_20261214.md). The common translate has no bearing on whether the union fills the field.

Along Rσ successive signs σ, the second differences of C are constant, equal to 2(σ−a). The block has Rσ+2 center positions and carries a quadratic of leading coefficient σ−a = 2σ mσ/ℓ there, including when the block wraps around the period boundary. If p≤Rσ+2 and p does not divide mσ, those positions contain the full image of a nondegenerate quadratic. Its size, like that of aQ, is (p+1)/2. The sum of two subsets of F_p with those sizes equals all F_p: for each target x, the first set must meet x minus the second. The wheel is filled. The case p|ℓ was already affine, so this proves the first primorial bound for every odd prime p≤Rσ+2. Applying both signs, a prime in both ranges not dividing d would have to divide m+ and m−, and then also d, a contradiction.

For the balance bound, the majority gaps in the sign tape are separated by the m minority signs. Thus Rmajor≥(ℓ−m)/m. Since |d|m≤2ℓ², the primorial bound and the prime number theorem give Rmajor≤(2+o(1))log ℓ (bounded Rmajor is harmless). Rearranging proves the claim. When the two signs each have a long monochromatic block, the second primorial bound can be much stronger: it puts the corresponding primes directly into d without the multiplicity factor.

The [exact period-107 lifetime](https://github.com/eliottcassidy2000/math/blob/efdc1857fd885120c90ab69e8e01338150687656/research/gilbreath_shortest_210_drift_rotation_exact_lifetime_20261214.md) is complementary: that one-minority word can survive a number of *finite* repetitions. Nonrealizability of indefinitely many repetitions does not locate the first failing prime label.

## Small exact replay

This checks every word of length 3–12 with both signs and nonzero drift for the local implications above. It is supplementary, not the proof. For each modular initial gap it enumerates one full set of counters n mod p in each phase. The phase formula uses integer n(n−1)/2 before modular reduction.

```js
const P=[3,5,7,11,13];
function fills(S,p){
 const l=S.length,d=2*S.reduce((a,b)=>a+b,0), m=x=>(x%p+p)%p;
 for(let g=0;g<p;g++){
   let gap=g;const A=[0];
   for(const s of S){A.push(A.at(-1)+gap);gap+=2*s;}
   const U=new Set();
   for(let n=0;n<p;n++)for(let i=0;i<l;i++)
     U.add(m(A[i]+n*(A[l]+i*d)+l*d*n*(n-1)/2));
   if(U.size!==p)return false;
 }
 return true;
}
let checked=0;
for(let l=3;l<=12;l++)for(let u=1;u<(1<<l)-1;u++){
 const S=Array.from({length:l},(_,i)=>u>>i&1?1:-1),d=2*S.reduce((a,b)=>a+b,0);
 if(d===0)continue;
 for(const p of P)if(d%p!==0){
   const hit=[-1,1].some(s=>{
     let run=0;const m=S.filter(x=>x!==s).length;
     if(m%p===0)return false;
     for(const v of [...S,...S]){
       run=v===s?run+1:0;if(run>=p-2)return true;
     }
     return false;
   });
   if(l%p===0||hit){
     checked++;
     if(!fills(S,p))throw Error("wheel counterexample");
   }
 }
}
console.log(checked,"local phase vetoes verified");
```
