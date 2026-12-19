# Can the 7·13·127 chart be forced by target congruences?

The [three-transfer bank](https://github.com/eliottcassidy2000/math/blob/642c868891a94168ea01cf717b684a08af1ed905/research/erdos-pollock-three-split-transfers-through-109-over-4.md) gives positivity in the represented norm window up to 109a²/4. But imposing these three factors on the norm Q constrains the target.

For the four-term tetrahedral target N, its exact equation is 3N=28a³−4a+3aQ; for the octahedral target it is 3N=112a³+8a+12aQ. In either case the bare center cubic has image sizes (7,9,85) modulo (7,13,127), so only 5355 of the 11557 target classes can even pass the bare four-term congruence. For example 3N≡1 mod 13 fails on the tetrahedral side.

Using the fifth slot for one more term removes this obstruction completely, even at all powers of the three primes. Let c denote its (shifted on the tetrahedral side) index. Its contribution to 3N is (c³−c)/2 or 2c³+c respectively. Modulo each prime, restrict a to a unit and require a nonzero derivative in at least one of a,c; the sum of the two cubics still hits every class. Then Hensel lifts those choices for any powers, keeping a a unit, and CRT combines the local pairs. This means all forced-split congruences are solvable for every target *locally* with the singleton. It does not produce a center dividing the exact residual target, a represented residual norm, or a center in the required height window.

Exact replay (numerator divided by 2 only where it is even; derivative multiplied by 2):
```js
for(const [A,B,C,D] of [[28,-4,1,-1],[112,8,4,2]]) {
  const sizes=[];
  for(const p of [7,13,127]) {
    const mod=x=>(x%p+p)%p, bare=new Set(), smooth=new Set();
    for(let a=0;a<p;a++){
      const f=A*a**3+B*a; bare.add(mod(f));
      if(a)for(let c=0;c<p;c++){
        if(mod(3*A*a*a+B) || mod(3*C*c*c+D))
          smooth.add(mod(f+(C*c**3+D*c)/2));
      }
    }
    sizes.push(bare.size);
    if(smooth.size!==p)throw Error([A,p,smooth.size]);
  }
  if(String(sizes)!=="7,9,85")throw Error(sizes);
}
```
