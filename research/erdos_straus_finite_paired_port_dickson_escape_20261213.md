# No fixed bank of paired Erdős–Straus ports is enough, assuming Dickson

**CONDITIONAL:** Given any finite set of odd m≡3 mod 4, and any invertible square progression p≡b mod B, Dickson's conjecture implies that infinitely many primes p≡1 mod 4 in that progression defeat **both** divisor-box charts at every chosen m. This includes each of the six usual square progressions modulo 840. There is also an unconditional explicit prime p=6,013,561 defeating both charts for m=3,7,11,15,19,23,27; it has a successful chart at m=31. No counterexample to Erdős–Straus is claimed.

The two charts in question are the [same signed-divisor graph](https://github.com/eliottcassidy2000/math/commit/498e8690c06aefd4438b973e0d89fb007ce83c9e) applied to N₁=(p+m)/4 and N₂=(pm+1)/4. If every prime divisor of N is a Jacobi +1 residue modulo m, all divisor residues lie on the same side of the Jacobi cut. Since (−1/m)=−1, there is no antipodal pair. This is stronger than merely observing that N itself is a square residue.

## 1. Square seeds close both graphs at once

Let s be an odd integer coprime to m, and put b₁=(s²+m)/4, b₂=(m s²+1)/4. Both are integral and coprime to m. For an odd prime ℓ dividing b₁ we have m≡−s² mod ℓ. If instead ℓ divides b₂, then m≡−s^(−2) mod ℓ. In both cases ℓ∤s (using gcd(s,m)=1 in the first case), so (m/ℓ)=(−1/ℓ). Jacobi reciprocity and m≡3 mod 4 give
```
(ℓ/m) = (m/ℓ)(−1/ℓ) = +1.
```
If 2 divides either b_i, then m≡7 mod 8 since s²≡1 mod 8. The supplementary law gives (2/m)=+1. Thus **every** prime divisor of either seed is a Jacobi +1 residue.

This explains the square-seed obstruction in both charts. But a square input is not a hard prime, so it takes an additional argument to transfer the obstruction to prime inputs.

## 2. Use the square seed as the common constant term

Choose an odd prime s, larger than the number of forms to follow and all chosen moduli, with s in one invertible square-root class of b modulo B. Dirichlet's theorem permits this. For each selected m define b₁,b₂ as above. Choose L divisible by 4,B and all 4m b₁, 4m b₂, with s∤L: these numbers are intrinsically coprime to s since s avoids B and m, and neither b_i is divisible by s.

Take the linear forms
```
P(t) = s² + Lt,
Q_(m,1)(t) = 1 + L/(4b₁) · t,
Q_(m,2)(t) = 1 + mL/(4b₂) · t.
```
Their distinct members are admissible: at every prime other than s, t=0 avoids every root; at s there are strictly fewer forms than residue classes, hence some residue avoids all roots. [Dickson's simultaneous-primality conjecture](https://www.ford126.web.illinois.edu/wwwpapers/phi_non_div_q.pdf#page=7) would supply infinitely many positive t at which they are all prime. For p=P(t), the two chart numbers are precisely b_i Q_(m,i)(t), and each new prime is 1 mod m. Hence all prime factors of each box stay on the Jacobi +1 side by §1, so no chosen chart succeeds. Also p≡s²≡b mod B and p≡1 mod 4. This is a single explicit admissible family for each chosen bank and progression.

This is different from the [primitive-rectangle height obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/11a1138b02ef654051362c3fdcdc8d336071a021/number-theory/erdos-straus-primitive-rectangle-slope-escape.md): a fixed port m can host rectangles of unbounded primitive height. We exclude every factor-budget possibility at those ports under the stated hypothesis. This is also compatible with density-one success at every fixed port: a set of simultaneous-prime inputs can be infinite and still have density zero.

## 3. Finite control in the progression 1 modulo 840

The two-chart test gives explicit witnesses with no appeal to Dickson. A prime 2,521 defeats all m<15, a prime 104,161 defeats all m<23, and 6,013,561 defeats all m<31, where m ranges over positive residues 3 mod 4. At the last prime, m=31 gives the distinct denominators
```
1,528,036; 93,210,196; 280,262,599,733,978.
```
The existence of this decomposition illustrates the point: defeating a port bank limits a method, not the conjecture.

```js
function factor(n){const xs=[];for(let d=2;d*d<=n;d+=d===2?1:2){let e=0;while(n%d===0){n/=d;e++}if(e)xs.push([d,e]);}if(n>1)xs.push([n,1]);return xs;}
function antipodal(N,m){
 let D=new Set([1]);
 for(const [p,e] of factor(N)){
   const old=[...D],q=p%m;let t=1;
   for(let i=1;i<=e;i++){t=t*q%m;for(const d of old)D.add(d*t%m);}
 }
 return [...D].some(u=>D.has(m-u));
}
function prime(n){return n>1&&factor(n).length===1&&factor(n)[0][0]===n;}
function fail(p,m){return p!==m&&!antipodal((p+m)/4,m)&&!antipodal((p*m+1)/4,m);}

for(const [p,B] of [[2521,15],[104161,23],[6013561,31]]){
 if(!prime(p)||p%840!==1)throw Error("bad prime");
 for(let m=3;m<B;m+=4)if(!fail(p,m))throw Error("bank not defeated");
}
const P=6013561n,[a,b,c]=[1528036n,93210196n,280262599733978n];
if(4n*a*b*c!==P*(a*b+a*c+b*c))throw Error("winning chart");
```
