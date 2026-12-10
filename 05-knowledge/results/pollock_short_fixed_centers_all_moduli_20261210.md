# Short common Pollock centers at every modulus

**Theorem.** For every ε>0 and every integer M≥2 there is a single center a=O_ε(M^(3/4+ε)), independent of N, such that each target N mod M has a representation

    T(a−u)+T(a+u)+T(a−v)+T(a+v)+T(c) ≡ N (mod M),

where T(x)=(x³−x)/6, all centered indices are at least 2, both radii are O_ε(M^(3/4+ε)), and c=O_ε(M^ε). The center can always be chosen coprime to M. This extends the [odd-modulus theorem](pollock_short_fixed_centers_all_odd_moduli_20261210.md); it is a modular conclusion, not a proof of integer coverage.

## 1. Set the first dyadic digits without a long progression

Fix a unit center a and put Z=N−4T(a). Write T(2w)=(4w³−w)/3. This map is a permutation mod 8: after multiplying its difference at w,w' by 3 the difference is (w−w') times the odd integer 4(w²+ww'+w'²)−1. Choose an even c=2w with T(c)≡Z−a mod 8; this is one class mod 16. Also choose c≡2 or 5 mod 9 so that T(c)≢Z mod 3 when 3|M, using T(2)=1 and T(5)=20. Thus c lies in a progression of step 144, with positive representative in [2,145].

For any remaining p|M, p≥5, at most three classes of the progression parameter are forbidden by T(c)≡Z mod p. The [exact inclusion–exclusion estimate](pollock_short_fixed_centers_all_odd_moduli_20261210.md) therefore gives an allowed c=O_ε(M^ε), uniformly in Z. The numerator Z−T(c) is a unit at all primes dividing M, and its quotient by a has a lift t≡1 mod 8: take the inverse of a modulo lcm(8,M). The same sieve with just one forbidden class per p≥5 gives a unit a in any interval of length O_ε(M^ε), by first restricting it to 1 mod 6. This will allow the center to be chosen above the uniform radius bound.

## 2. A dyadic chart with square-root Fourier decay

Let t be a 2-adic integer with t≡1 mod 8. On one branch of the circle take

    u=1+4f(y),  v=4y,
    f(y)+2f(y)²=(t−1)/8−2y².

The map x↦x+2x² is a bijective isometry on Z₂: its difference is (x−x') times the unit 1+2(x+x'), so it permutes every finite quotient. Thus f is well defined and 1-Lipschitz, in fact v₂(f(y)−f(z))≥v₂(y−z)+1. The points satisfy u²+v²=t identically. Give the branch the probability measure induced by uniform y, projected modulo 2^j.

For a character of conductor 2^m, remove the common frequency power of 2 first. At primitive frequencies A,B, for m≥3 the absolute value of the dyadic Fourier coefficient is the absolute value of the normalized sum of e_(2^n)(Af(y)+By), where n=m−2. At m≤2 use the trivial bound. Subtract the equations for f(y+h) and f(y), and put δ=f(y+h)−f(y). The identity

    (1+4f(y))δ+2δ²=−4yh−2h²

shows that modulo 2^(2v₂(h)) we have δ≡hf'(y), where

    f'(y)=−4y/(1+4f(y)).

Moreover f'/4 is itself an isometry: the numerator of the difference between y/(1+4f(y)) and z/(1+4f(z)) is (y−z)(1+4f(z))+4z(f(z)−f(y)). Its second summand has strictly larger valuation than the first.

Now put k=floor(n/2), split y=y₀+2^(n−k)w, and sum w modulo 2^k. Taylor's identity above makes the inner sum zero unless Af'(y₀)+B≡0 mod 2^k. If A is odd this condition has at most four residues mod 2^k, by the isometry (for k≤2 the claim is trivial). If A is even and B is odd, there are no residues for k≥1; for k=0 use the trivial bound. Consequently the normalized coefficient is at most min(1,4·2^(−k)), in particular at most 12·2^(−m/2). The point of using this branch is that it needs neither a smoothness claim for the whole circle modulo 2 nor a uniform count of all its singular lifts.

## 3. Combine the local probability measures before summing divisors

For the odd prime powers use the uniform solution measure on their unit circles. The [odd prime-power Fourier estimate](pollock_short_fixed_centers_all_odd_moduli_20261210.md) and its exact smooth-lift count give a bound 3p^(−m/2) for a local character of conductor p^m>1. At zero frequency the local coefficient is one. The CRT product measure μ is supported on actual solutions mod M and satisfies

    μ̂(0,0)=1,
    |μ̂(A,B)| ≤ 12·3^ω(M) sqrt(gcd(A,B,M)/M).

Take the positive triangular weight W on |u|<L with unnormalized transform Ŵ(0)=L, Ŵ≥0. The expected W(u)W(v) under μ has common zero contribution L²/M². The remaining contribution is O(3^ω(M)/sqrt(M)), as follows. At d|M the nonzero transform mass on frequencies that are multiples of d is U_d=O(min(M/d,M²/(Ld²))), from the squared sine formula and positivity. Charge sqrt(gcd(A,B,M)) by the sum of sqrt(d) over common divisors. The common zero is deleted, so the transform mass to charge is U_d²+2LU_d, not (U_d+L)². Uniformly for L≤M the first part sums to O(M²) by sum d^(−3/2); the second part is also O(M²), since U_d≤M²/(Ld²) and sum d^(−3/2) is bounded. Multiply by M^(−5/2) to obtain the stated error.

Thus for L=O_ε(M^(3/4+ε)) the weighted expectation is positive. For this argument one can reduce ε to below 1/4 and handle bounded M by using a full system of radii. Choose the unit a≥L+2 by the short interval sieve before seeing N. The identity T(a−r)+T(a+r)=2T(a)+ar² then gives the five positive terms. At p=2 the branch fixes the low-digit shapes: u≡1 mod 4 and v≡0 mod 4. This costs a constant, not a power of M.

## Finite replay and archive links

The following checks the chart equation and normalized Fourier bound through depth ten on sampled frequencies, and checks every singleton target in nine mixed moduli. It is a check, not part of the proof.

~~~js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const T=c=>(c*c*c-c)/6;
let checked=0;
for(let j=1;j<=10;j++) {
  const q=2**j;
  for(const t of [1,9,41,73]){
    const f=new Map();
    for(let x=0;x<q;x++)f.set((x+2*x*x)%q,x);
    if(f.size!==q)throw Error("chart is not a permutation");
    const pts=[];
    for(let y=0;y<q;y++){
      const X=((t-1)/8-2*y*y)%q;
      const u=1+4*f.get((X+q)%q),v=4*y;
      if((u*u+v*v-t)%q!==0)throw Error("chart point");
      pts.push([u,v]);
    }
    let r=1987;
    for(let k=0;k<48;k++){
      r=(r*48271)%2147483647; const A=r%q;
      r=(r*48271)%2147483647; const B=r%q;
      let re=0,im=0;
      for(const [u,v] of pts){const a=2*Math.PI*((A*u+B*v)%q)/q;re+=Math.cos(a);im+=Math.sin(a);}
      const g=gcd(gcd(A,B),q);
      if(Math.hypot(re,im)/q>12*Math.sqrt(g/q)+1e-10)throw Error("Fourier bound");
      checked++;
    }
  }
}
const mod=(a,q)=>(a%q+q)%q;
for(const m of [8,16,24,72,120,240,720,1440,5040]){
  let a=113;while(gcd(a,m)!==1)a++;
  const odd=m/(m&-m);
  for(let z=0;z<m;z++){
    let yes=false;
    for(let c=2;c<=1008;c+=2){
      if(mod(z-T(c)-a,8)===0 && gcd(z-T(c),odd)===1){yes=true;break;}
    }
    if(!yes)throw Error("no singleton");
  }
}
console.log(checked, "Fourier samples checked");
~~~

- The [Berggren two-colour sector](https://github.com/eliottcassidy2000/math/commit/37cd4812cc65a7c8788b6a18d76a745b0e5a8ae1) makes the odd denominator and parity class of rational unit directions explicit. This suggested isolating a dyadic circle branch rather than trying to apply odd-modulus smoothness.
- The [March tournament grid overlaps](https://github.com/eliottcassidy2000/math/commit/f29d7762646a196bb1b969ed1a20039971ecebe3) locate the exceptional orbit before using inherited symmetry. Here the single common zero must be removed before charging divisor sublattices.
- The [March cross-field tournament ledger](https://github.com/eliottcassidy2000/math/commit/263534b8dc4b9728f69f67995e7563af7032d562) compares the interval's Dirichlet-kernel description with its weak expansion. Here a squared interval kernel is used for positivity; the mixing is supplied separately by the circle.
