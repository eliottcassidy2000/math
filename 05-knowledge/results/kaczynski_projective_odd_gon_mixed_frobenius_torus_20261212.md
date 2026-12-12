# Exact mixed Frobenius rotations for all odd projective polygons

Extends [Euler's composite-length count](https://github.com/eliottcassidy2000/math/blob/1866251a0729934c0daa225cb3fb64e3cddc357f/05-knowledge/results/euler_projective_composite_gon_frobenius_stabilizers_20261212.md) from the field of degree N over F2 to arbitrary F_(2^f), and [the prime-gon formula](kaczynski_prime_gon_semilinear_quotient_20261212.md) from prime to odd composite length N≥5. The new sector is a rotation where part of the return is Frobenius and part is an ordinary projectivity. It is not in general a pure field return.

Let X be N distinct ordered directions in P^1(F_(2^f)) modulo PGL2. Take sigma of order e with fixed field F_Q, and a rotation of order k|N. Put m=gcd(k,e), h=k/m. Define fall(D,k,t)=D(D−k)...(D−(t−1)k), with zero for insufficient available k-cycles.

* k=1: choose distinct points over F_Q after normalizing three, giving (Q−2)_(N−3) (ordinary falling factorial, zero if insufficient).
* k>1, h=1: let D=sum_(j|k) μ(k/j)(Q^j+1). The fixed count is fall(D,k,N/k)/[Q(Q²−1)].
* h>1: unless h|Q−1 or h|Q+1, the count is zero. Otherwise set ε=2 in the split case h|Q−1 and ε=0 in the nonsplit case h|Q+1. Let m_parallel be the full divisor of m supported on primes dividing h, and let m_perp=m/m_parallel. Then put
```
D = sum_(j|m_perp) μ(m_perp/j) ( Q^(m_parallel j) + 1 − ε ).
fixed = (φ(h)/2) · fall(D,k,N/k)/(Q+1−ε).
```

The mirror count follows the prime-gon proof unchanged. With t=(N−1)/2 it is the product over j=1..t−1 of Q²−Q−2j if e is even, or Q−2j if e is odd, with the same zero convention. Thus the full semilinear dihedral orbit count follows by Burnside: for each e|f use φ(e) field automorphisms with Q=2^(f/e), φ(k) rotations per k|N, and N mirrors; divide the sum by 2Nf. Euler's setting has h=1 for every k, as expected.

## Derivation: the residual torus norm

Normalize three slots. The fixed condition implies invariance under sigma^k, so the normalized tuple is over K=F_(Q^m). Its unique implementing semilinear map T=L sigma permutes slots in cycles of length k. T^k=1 because it fixes three points, and T^m=M is a projectivity of exact order h (a proper smaller order would contradict distinct slots).

If h=1, finite-field descent untwists T to pure sigma and PGL2(F_Q) acts freely on the ordered tuples. The degree-k point count gives the stated answer. Otherwise M is semisimple of odd order. Its ratio of eigenvalues is of order h. Since T commutes with M, sigma preserves the unordered pair of reciprocal eigenvalue ratios. The automorphism on the splitting-degree-two extension of K may be chosen to fix F_(Q²), since m is odd. It has odd order m, so it cannot interchange the ratios. Consequently in the split case the ratio lies in F_Q, and in the nonsplit case in F_(Q²) and has norm one to F_Q. In either case M is conjugate over K to a projectivity defined over F_Q. Its class is determined by the ratio up to inversion, giving φ(h)/2 possibilities.

Once M is so fixed, L lies in its projective centralizer, a torus, since L sigma centralizes M and sigma fixes M. The equation T^m=M is exactly the norm of L in the torus. It is solvable: in the split case use the norm K*→F_Q*, and in the nonsplit case use the norm F_(Q^(2m))*→F_(Q²)* modulo the scalar norm K*→F_Q*. The torus norm kernel equals the image of z→z/sigma(z): one inclusion telescopes and equality follows from surjectivity and the fixed torus order. Thus for each M class all choices of T are conjugate, and residual equivalences form the F_Q torus of order Q+1−ε. It acts freely on each eligible ordered tuple.

For j|k, let b=gcd(m,j). The semilinear power T^j has underlying field order m/b and (T^j)^(m/b)=M^(j/b). If this last map is identity, descent gives Q^b+1 fixed points. Otherwise only eigenpoints of M can be fixed: both are fixed in the split case (they are rational over F_Q), neither exists over K in the nonsplit case (m odd). Hence the fixed count is ε in that case. Möbius inversion gives the exact k-period points. The ε baseline cancels, and h|j/b holds exactly when j contains the full prime-power part of k on primes dividing h. Such divisors are precisely h·m_parallel·j0 with j0|m_perp and b=m_parallel·j0. This proves D. Each specified slot cycle chooses one point of exact period k; already chosen point-orbits remove k choices.

## Physical induced guards in the transitive sector

[Hadamard's four-cycle obstruction](https://github.com/eliottcassidy2000/math/commit/689de7bc268c4a5992e01c12ad84935e7f7e704e) extends here whenever k=N, without a prime-length hypothesis. Normalize consecutive determinants to one (odd N makes the scaling solution unique in characteristic two). The implementing semilinear map preserves the normalization and incidence, so its transitive rotation makes every translate of a chord a chord. A chord and its translate by one, with the ordinary two sides between their endpoints, would be a four-cycle. The determinant-one graph has at most one common neighbor for any two distinct vertices: independent vertices give two independent linear equations for the neighbor; dependent distinct vertices give inconsistent equations. Thus no extra chords exist. Smaller-order rotation twists are direction-polygon counts only.

At N=9 and field automorphism order three there are 21 normalized induced tuples per prescribed full rotation after quotienting by PGL2 for Q=4, and 57 for Q=8. In the first case the ordinary projective return is split and excludes two eigenpoints, leaving 63 points of exact period nine; in the second it is nonsplit and all 513 projective points have exact period nine. At N=15, Q=4 and field automorphism order five, there are 340: here the return and field orders are coprime and only 1020 of 1025 points have exact period fifteen.

This gives a finite gluing rule separating field transport from a residual torus element. It does not lift that torus transport to an integral absolute shtuka.

## Independent literal orbit replay for the mixed examples

With M(x)=1/(x+1), use L=t I+M as a matrix and look for literal T=L sigma with T^m=M. The program checks T^m on three points and then counts all periods literally.

```js

function check(f,d,k,want){
 const q=1<<f,m=f/d,Q=1<<d;
 function deg(x){return 31-Math.clz32(x)}
 function rem(x,y){while(x&&deg(x)>=deg(y))x^=y<<(deg(x)-deg(y));return x}
 let P;for(let p=q+1;p<2*q;p+=2)if(!Array.from({length:(1<<((f>>1)+1))-2},(_,i)=>i+2).some(t=>!rem(p,t))){P=p;break}
 const mul=(a,b)=>{let x=0;while(b){if(b&1)x^=a;b>>=1;a<<=1;if(a&q)a^=P}return x}, pow=(x,n)=>{let a=1;while(n){if(n&1)a=mul(a,x);x=mul(x,x);n>>=1}return a};
 const div=(a,b)=>b?mul(a,pow(b,q-2)):q;
 const M=x=>x===q?0:div(1,x^1);
 for(let t=0;t<q;t++){
  if((mul(t,t^1)^1)===0)continue;
  const T=x=>{if(x===q)return t;x=pow(x,Q);return div(mul(t,x)^1,x^t^1)};
  const run=(x,r)=>{while(r--)x=T(x);return x};
  if(![0,1,q].every(x=>run(x,m)===M(x)))continue;
  let fixed=0,exact=0;for(let x=0;x<=q;x++){
   if(run(x,k)===x)fixed++;
   if(run(x,k)===x&&!Array.from({length:k-1},(_,i)=>i+1).some(j=>k%j===0&&run(x,j)===x))exact++;
  }
  if(fixed!==q+1||exact!==want)throw Error([f,d,k,exact]);
  return [f,d,k,exact,t,P];
 }
 throw Error("no norm lift")
}
console.log([check(6,2,9,63),check(9,3,9,513),check(10,2,15,1020)]);
```
