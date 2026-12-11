# Exact iterated window law for ordinary numerical-semigroup packets

Use the [numerical-semigroup dictionary and slice composition](https://github.com/eliottcassidy2000/math/blob/aeceb114c0e6458dc812b79121ead45e06b87aae/05-knowledge/results/hadamard_signed_interval_numerical_semigroup_window_dictionary_20261211.md). Call a normalized polynomial of degree a ordinary when its legal windows are exactly the positive lengths ≥a. There may be several non-reciprocal, non-homometric polynomials of that degree with the same ordinary window set. Choose any such polynomial at each layer.

**Theorem.** For a fixed radix a≥3, let F^(k) be the product of arbitrary ordinary degree-a factors, with the i-th evaluated at X^(a^i), i=0,...,k−1. Its legal positive lengths are exactly the nonempty suffix sums of (a,a²,...,a^k) and every length at least C_k=a+...+a^k. This holds more generally with varying radices a_i≥3 provided no even a_i is immediately followed by 3. With varying radices replace that displayed list by the running products a_0,a_0 a_1,...,a_0···a_(k−1). It holds for every choice of factors, not only for reciprocal choices in one homometric class.

**Proof.** Let a be the outer radix, let b be the first inner radix, and let C be the inner conductor. Below C every legal inner length including zero is divisible by b, and the largest is C−b by the inductive suffix-sum formula. Since the outer factor has degree a, its interval of length a has residue representatives e_r=r+aε_r with ε_r∈{0,1}, r=0,...,a−1. For a proposed N=av+u with 0≤u<a the inner shifts are v+w_r where

    w_r = floor((r+u)/a) + ε_r−ε_((r+u) mod a).

Their sum is av+u (so ∑w_r=u), and each w_r lies between −1 and 2. For u=0 they all equal v. These supply exactly the outer multiples from the inner suffix list; all N≥aC+a work because this is the degree/conductor of the full packet.

Suppose 0<u<a, N<aC+a. The outer factor is ordinary, so some carry w_r=-1: otherwise all shifts at N=u would be legal against the inner semigroup of *all* nonnegative integers, meaning u was already legal for the outer factor. In particular there are at least two distinct carries. If v≤C−3 all shifts are below C and must be divisible by b. A span of three can allow that only for b=3 and carries exactly {−1,2}. If v≥C−2 and b≥4, the shift v−1 is at least C−3, strictly above C−b, and still below C since v≤C; it is illegal. If b=3 and v≥C−1, the same shift is again illegal. If b=3 and v=C−2, only v−1=C−3 or v+2=C are legal possibilities, so again the carry set would have to be {−1,2}.

That exceptional carry set forces u=a/2: a carry 2 can occur only at an overflow position, and −1 only at a non-overflow position. Hence the sum of the carries is 2u−(a−u), which must equal u. The hypothesis rules out this even-outer/inner-3 configuration and closes the induction.

**Sharp mixed exception.** The carry set {−1,2} occurs precisely when u=a/2, all first-half representatives are unshifted, and all second-half representatives are shifted. The outer signed factor is then 1−X^(a/2)+X^a. If the inner first radix is 3 and its legal list has the stated suffix form, the nonmultiple N=av+a/2 below the new conductor is legal exactly when both v−1 and v+2 are in the inner semigroup. Example: (1−X²+X⁴)(1−X⁴+X^12) has legal window 6 despite the base radices (4,3); the two inner shifts are 0 and 3. Thus one cannot simply assume a clean suffix law for all mixed radices. The test pinpoints the cancellation that survives.

This normal form gives a choice-insensitive family of physical binary windows. To obtain identical clone responses, restrict the factors to an autocorrelation class (in particular choose either orientation of any fixed factor at each layer). The theorem alone does not say different autocorrelation classes have identical clone responses.

Replay: 292 ordinary factors of degrees 3 through 10 and 278,882 explicit slice tests at the first two recursive compositions.

```js
const assert=require("node:assert/strict");
const legal=(n,c,k)=>{if(n<0)return false;let total=0;for(let j=k;j>=1;j--){total+=c**j;if(n===total)return true;}return n===0||n>=total;};
let factors=0,checks=0;
for(let c=3;c<=10;c++)for(let mask=0;mask<1<<(c-2);mask++){
 const t=[1,...Array.from({length:c-2},(_,i)=>(mask>>i)&1),0];
 const T=j=>j>=c||t[j]===1;
 const ordinary=Array.from({length:c-1},(_,i)=>i+1).every(n=>t.some((v,i)=>v&&!T(i+n)));
 if(!ordinary)continue;
 factors++;
 const e=t.map((v,r)=>r+(v?0:c));
 let D=c;
 for(let k=1;k<=2;k++){
  const M=c*D+c;
  for(let n=0;n<=M+4;n++){
   const ok=e.every((v,r)=>legal((n+v-e[(r+n)%c])/c,c,k));
   assert.equal(ok,legal(n,c,k+1));checks++;
  }
  D=M;
 }
}
console.log({factors,checks});
```
