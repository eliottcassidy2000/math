# One marked index across tetrahedral, octahedral and cubical selectors

For the same integer x, write T=(x³−x)/6 (the shifted tetrahedral family), O=(2x³+x)/3 and C=x³. Thus O=4T+x and C=6T+x. The independent selector question in the [octahedral smooth-modulus result](https://github.com/eliottcassidy2000/math/blob/9b690c423f6c00551e68ac95eb5adc7997d53ebd/research/pollock-octahedral-one-selector-smooth-modulus-height.md) is different from the question of realizing prescribed T, O and C residues with *one physical index*. The joint question has an exact all-modulus answer.

Given targets (a,b,c) mod m, let r be the least residue of b−4a mod m. Put d=gcd(m,6), D=3 if 3|m and 1 otherwise, and multiply D by 2 if 2|m and r is even. Then a lift exists exactly when

    c ≡ b+2a (mod m),     a ≡ T(r) (mod m/D).

When it exists, the indices are exactly one residue class mod mD. In particular 3 contributes a ternary carry unconditionally when it divides m. At 2, the extra bit is needed on the even half of the marked indices, whereas the odd half is blind to it.

Proof: the first linear identity fixes x=r+mt. Expanding and reducing modulo m gives

    T(r+mt) − T(r) ≡ (m/d)·(((6/d)⁻¹ (3r²−1) t) mod d) (mod m),

where the inverse is taken mod d. The discarded terms in the numerator are multiples of 6m: on the primes in d they contain m, and on the primes in 6/d they vanish because T takes integer values and m is coprime to those primes. Equivalently multiply the congruence by 6/m after noting that 6[T(r+mt)−T(r)]/m is the integer t(3r²−1)+3rmt²+m²t³; modulo d only the first term remains. At 3 its coefficient is −1. At 2 its coefficient is 1 for r even and 0 for r odd. Thus the image of the carry is exactly the multiples of m/D and each successful congruence fixes t mod D. The C condition is then automatic.

So the number of realizable triples modulo m is m·3^[3|m] if m is odd and (3m/2)·3^[3|m] if m is even. The global marked period is exactly m gcd(m,6): the linear readout x mod m forces a multiple of m, and all carries must repeat, including the even 2-adic branch. Its least nonnegative representative is found by CRT on t; take the least positive representative if zero is excluded. The compatibility and height statements concern the same integer, not single-family densities or a proof of fixed-slot Pollock coverage.

Replay:
```js
const T=x=>(x**3-x)/6;
const mod=(x,m)=>((x%m)+m)%m;
for(let m=1;m<=120;m++){
 const d=(m%2?1:2)*(m%3?1:3), p=m*d, seen=new Map;
 for(let x=0;x<p;x++){
   const a=mod(T(x),m),b=mod(x+4*T(x),m),c=mod(x**3,m);
   const key=[a,b,c].join();
   if(!seen.has(key))seen.set(key,[]);
   seen.get(key).push(x);
 }
 const expected=(m%2?m:3*m/2)*(m%3?1:3);
 if(seen.size!==expected)throw Error("image size");
 for(const [key,ls] of seen){
   const [a,b,c]=key.split(",").map(Number), r=mod(b-4*a,m);
   const D=(m%2||r%2?1:2)*(m%3?1:3);
   if(mod(c-b-2*a,m)||mod(a-T(r),m/D)||ls.length!==d/D ||
      ls.some((x,i)=>i&&x-ls[i-1]!==m*D))throw Error("joint fiber");
 }
}
```
