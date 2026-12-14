# Sampled affine branch symmetries die after a bounded number of odd-adic lifts

The [mixed odd Collatz table classification](https://github.com/eliottcassidy2000/math/blob/bd3918dd56dd229d9dafeb992450dcf125da8569/research/signed_collatz_mixed_odd_tables_fiber_monodromy_20261214.md) finds genuine finite branch symmetries. A lift test distinguishes those permutations from symmetries of the entire compatible tower. Even if only every r-th halving transition is retained, the number of extra digits needed to erase every finite ambiguity is bounded, and for even Collatz r it is exact.

**Theorem.** Let ℓ be an odd prime and consider H(x)=x/2 and O±(x)=(ℓx±1)/2 modulo ℓ^a. Keep only H^r and O± with their labels fixed. Let s be the multiplicative order of 2^r modulo ℓ and let d=v_ℓ(2^(rs)−1). Every signed branch conjugacy J satisfies
`J(x)≡−x modulo ℓ^max(0,a−d)`
pointwise. The congruence is sharp at every level when s=1. In particular for Collatz (ℓ=3) it takes at most d=1+v₃(r) extra digits to kill every finite-table ambiguity at an earlier level, and that number is exact for even r. On the full compatible ℓ-adic tower, negation is the unique signed conjugacy for every fixed r. This concerns labelled modular diagrams without the integer parity guards.

**Proof.** Compose J with negation to obtain C commuting with H^r and O=O+. The unique fixed point of O is x*=1/(2−ℓ), a unit; hence C(x*)=x*. For a≤d the claim is vacuous. Otherwise write O^d(x)=u^d x+c with u=ℓ/2 and c=(1−u^d)x*. Its image I is the class x* mod ℓ^d. The conjugate H^(rs) O^d H^(−rs) has the same linear part and constant hc, h=2^(−rs). The two outputs differ by t=(h−1)c of valuation exactly d; both maps have the same image I.

Because C commutes with both maps it commutes, on I, with translation by t: for any y=O^d(x), the other output is y+t, and evaluating both maps at C(x) gives C(y+t)=C(y)+t. No inverse to O is used. The single translation covers I, and the anchor x* is fixed, so C fixes I pointwise. Consequently O^d(C(x))=O^d(x), which implies C(x)−x is divisible by ℓ^(a−d).

If s=1 put k=max(0,a−d). The affine map C(x)=x+ℓ^k(x−x*) is a permutation because its multiplier 1+ℓ^k is a unit (also for k=0). It commutes with O since both are homotheties about x*. Its commutator with H^r is the constant with sign ±ℓ^k(1−2^(−r))x*, zero modulo ℓ^a since k+d≥a. Finally C(0)−0 has valuation exactly k, which proves sharpness and the exact required delay. For ℓ=3, s=1 if r is even and 2 if r is odd. Expanding (1+3)^n, or iterating its cubing valuation step, gives v₃(4^n−1)=1+v₃(n). This yields the stated d in both cases.

**Tower consequences.** A compatible family reduces from arbitrarily large a, so the bound forces equality with negation at each finite level. For the original unsampled mixed tower `3^a b`, with 3∤b fixed, the cited classification shows directly that every centralizing permutation at level a fixes the previous modulus `3^(a−1)b`; no extra finite symmetry lifts even *one* level. In contrast, sampling r even with 3^j dividing r gives a sharp j+1 digit delay on the pure 3-tower. Thus finite level fiber monodromy and preservation of all charts in a compatible tower are different tests. There is no claim about Collatz termination, the Gilbreath wall, or an absolute shtuka.

## Replay

The following verifies the transitive translation on the forced fiber whenever a>d, plus all values of the sharp affine witness when s=1, for 210 triples and 70 sharp cases.

```js
function replay(){
 let checks=0,sharp=0;
 for(const p of [3,5,7]) for(let r=1;r<=14;r++){
  let s=1;for(let t=2**r%p;t!==1;t=t*2**r%p)s++;
  let v=(2n**BigInt(r*s))-1n,d=0;for(;v%BigInt(p)===0n;v/=BigInt(p))d++;
  for(let a=1;a<=5;a++){
   const m=p**a,mod=x=>((x%m)+m)%m,div2=x=>x%2?(x+m)/2:x/2;
   const H=(x,n)=>{for(let j=0;j<n;j++)x=div2(x);return x;};
   const O=(x,n)=>{for(let j=0;j<n;j++)x=div2(mod(p*x+1));return x;};
   const x0=Array.from({length:m},(_,x)=>x).find(x=>O(x,1)===x);
   if(a>d){
    const t=mod(H(O(0,d),r*s)-O(0,d)), seen=new Set();
    for(let y=x0,k=0;k<m/p**d;k++,y=mod(y+t))seen.add(y);
    if(seen.size!==m/p**d||!Array.from(seen).every(y=>mod(y-x0)%p**d===0))throw Error('translation');
   }
   if(s===1){
    const k=Math.max(0,a-d),C=x=>mod(x+p**k*(x-x0));
    if(new Set(Array.from({length:m},(_,x)=>C(x))).size!==m||(mod(C(0))%p**(k+1)===0))throw Error('sharpness');
    for(let x=0;x<m;x++){
     if(C(H(x,r))!==H(C(x),r)||C(O(x,1))!==O(C(x),1))throw Error('commutation');
    }
    sharp++;
   }
   checks++;
  }
 }
 return [checks,sharp];
}
if(replay().join()!=="210,70")throw Error("census");
```
