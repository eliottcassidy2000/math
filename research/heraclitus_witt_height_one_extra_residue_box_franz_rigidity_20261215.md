# A one-extra-point cyclic height box is rigid up to signed mixed radix

The [marked height invariant](https://github.com/eliottcassidy2000/math/commit/513cdf1a48cb2f0288b80c6214c89943bfd2e416) is the covering radius of the named congruence kernel. The [perfect volume case](https://github.com/eliottcassidy2000/math/commit/3a15be00894c450ca915c4671cb5f8ac3d7686af) allows separate unit twists in radix slots. Here the box has precisely **one more point than the cyclic index**. That one repeat forces a different, more rigid model: all coefficients are units and there is just one common unit, up to individual signs.

Fix named side lengths s_i≥2, d≥2, N=product s_i−1. The digit-to-residue map is
```text
(v_1,…,v_d) ↦ Σ a_i v_i mod N,     0 ≤ v_i < s_i.
```
It covers all N residues iff for some ordering (i_1,…,i_d), common unit u, and independent signs ε_i,
```text
a_(i_j) = ε_(i_j) u · product_(k<j) s_(i_k) mod N.
```
For N>3 the number of labeled coefficient arrays attaining coverage is (d−1)! · 2^(d−1) · φ(N). For N=3 it is four. Translating the box in coordinate space does not change covering, so this applies to centered odd-side radius charts as well.

## Proof: the duplicate residue triggers a cyclotomic independence test

The coverage multiset has one occurrence of every element plus one duplicate residue b. Evaluate its generating identity at any nontrivial Nth root z. The result is a product of digit polynomials equal to z^b. In particular each individual digit polynomial is an algebraic unit at each such z: its product with the other factors is a root of unity. If gcd(a_i,N)>1, there exists a nontrivial root z with z^(a_i)=1; then its digit polynomial is the rational integer s_i≥2, which is not an algebraic unit. Thus all a_i are units, even if N is composite. The s_i are also units modulo N because each divides N+1. Divide the geometric sums to obtain
```text
product_i (1−z^(s_i a_i))/(1−z^(a_i)) = z^b
```
at **every** nontrivial Nth root. Multiply by the conjugate identity so the right side is one. The exponent differences on the unit residues are symmetric under negation and sum to zero. [Franz's independence lemma, as stated in Wang, Theorem 3.2](https://msp.org/agt/2006/6-3/agt-v6-n3-p19-p.pdf#page=8), therefore makes each difference zero. Equivalently the multisets of sign classes of s_i a_i and a_i agree. This is where nonprimitive characters matter; comparing only one pure-prime valuation table would not justify the step.

Choose a matching permutation of the slots with s_i a_i matching a_(next) up to sign. On any cycle I, multiplication of the relations forces product_(i∈I)s_i≡±1 mod N because all coefficients are units. If N>3 and I is nonempty proper, its product is at least 2 and at most (N+1)/2<N−1, impossible. Hence the permutation is one d-cycle. Traversing it gives exactly the stated signed mixed-radix array. If N=3 then the only box here is 2×2 and both coefficients are units, yielding the same description directly. Conversely positive radix digits fill the integer interval [0,N] exactly once; changing signs translates this residue multiset after reversing the corresponding digits, and common multiplication by a unit preserves coverage.

For N>3, the sign classes of the successive radix prefix products are all distinct: equality would force a proper partial product congruent to ±1 by dividing the shorter prefix. Thus the matching cyclic order is determined by the coefficient array; every cyclic order has d choices of starting coordinate, and global negation of the common unit can be absorbed into all signs. This gives the stated count.

The mixed-length case (3,4,5) gives 60 points covering modulus 59, with exactly 464 labeled covering rows, including (1,3,12); separate unit twists do not generally survive. This connects the previous level-five 60 discussion to a concrete box calculation, **not** to the value −1/12 or to a proof of global height control. The cyclotomic step uses the same independence theorem that appears in lens-space torsion, but the objects here are finite congruence charts, not manifolds.

Direct exhaustive check at nine small box shapes:
```js
function check(){
const gcd=(a,b)=>b?gcd(b,a%b):a;
const fact=n=>n<2?1:n*fact(n-1);
const data=[];
for(const s of [[2,2],[2,3],[2,2,2],[2,3,3],[2,2,2,2],[3,3],[3,3,3],[2,3,5],[3,4,5]]){
 const n=s.reduce((a,b)=>a*b)-1,d=s.length;
 const C=new Int32Array(n), a=[];let count=0;const U=Array.from({length:n},(_,i)=>i).filter(i=>gcd(i,n)===1);
 function cover(i,acc){if(i===d){C[acc]++;return;}for(let m=0;m<s[i];m++)cover(i+1,(acc+m*a[i])%n);}
 function forms(i){if(i===d){C.fill(0);cover(0,0);if(C.every(t=>t))count++;return;}for(let v=0;v<n;v++){a[i]=v;forms(i+1);}}
 forms(0);
 const expected=n===3?4:fact(d-1)*U.length*2**(d-1);
 if(count!==expected)throw {s,n,count,expected};data.push([s,n,count]);
}
return data;
}
console.log(check());
```
