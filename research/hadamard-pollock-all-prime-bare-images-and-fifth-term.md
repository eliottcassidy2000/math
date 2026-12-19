# Every prime at least 5: bare target counts and smooth fifth-term lifts

The [7·13·127 fiber table](https://github.com/eliottcassidy2000/math/blob/008276a470e655f5580380a5c17766419729a1a5/research/erdos-pollock-bare-target-prime-power-fibers.md) generalizes to all primes \(p\ge5\). Both solids have the same unrestricted bare target-image size at all powers of each such prime. A fifth term gives all target residues with a **regular unit center** at all primes \(p\ge7\). At 5 it does the same for octahedra, but tetrahedra have a sharp exception: targets divisible by 5 require a nonunit center. The center derivative can still be kept a unit there.

For \(Q\equiv0\bmod p^k\), the target equation is \(3N=f(a)+g(c)\), with center and singleton cubics
\[
(f,g)=(28a^3-4a,\,(c^3-c)/2),\quad (112a^3+8a,\,2c^3+c).
\]
All statements here concern the congruence, not a represented residual norm at the requested height.

## Uniform bare images

For \(h(x)=A x^3+B x\) with \(AB\ne0\bmod p\), \(p\ge5\), the image size is \(I_p=(2p+\chi_p(-3))/3\). Exactly \(s=1+\chi_p(-B/(3A))\) values have two distinct roots, and \((p-\chi_p(-3)-3s)/6\) have three. Indeed the collision conic \(x^2+xy+y^2=-B/A\) has \(p-\chi_p(-3)\) solutions: it is a nonzero product fiber when split and a nonzero quadratic-extension norm fiber otherwise. It has \(s\) diagonal points. Each critical \(r\) has its own critical value and another, regular, preimage \(-2r\), by \(h(x)-h(r)=A(x-r)^2(x+2r)\). Off the diagonal each two-root fiber contributes two ordered pairs and each three-root fiber contributes six. This gives the formulas.

Every image value therefore has a regular preimage; every *nonzero* image value has a regular unit preimage. At zero, a unit preimage exists exactly when \(-B/A\) is a square. Lifting by the regular preimage gives the mod-\(p\) counts times \(p^{k-1}\) at modulus \(p^k\), also with the unit-center restriction. At 7 both center cubics are invertible linear maps mod 7 and all lift regularly.

## Smooth lift with the singleton

For \(p\ge11\), the regular-unit image of \(f\) has at least \(I_p-1\) elements while \(g\)'s image has \(I_p\). For any target \(m\) the first set and \(m-\mathrm{im}(g)\) intersect in at least \(2I_p-1-p>0\) values. At 7 the corresponding sizes are six and five. For each matching pair mod \(p\), generate \(p^{k-1}\) distinct lifts by lifting the singleton freely and solving for the center by its unit derivative. CRT then combines any of these choices across primes.

At 5 the tetrahedral center's unit image is \(\{1,4\}\), both regular, and the singleton image is \(\{0,2,3\}\). Their sum misses exactly zero. Taking \(a=c=0\bmod5\) repairs that residue with regular nonunit center because \(f'(0)=-4\). This is necessary, since all unit centers were already included in the missed sumset. For octahedra the regular unit center image is \(\{0,2,3\}\), the same as the singleton image, and their sum is all of \(\mathbb F_5\). These tests lift to every power.

```js
for(let p=5;p<400;p++){
 if(Array.from({length:p-2},(_,i)=>i+2).some(d=>d*d<=p&&p%d===0))continue;
 const m=x=>(x%p+p)%p, sq=new Set(Array.from({length:p},(_,i)=>m(i*i)));
 const I=(2*p+(sq.has(m(-3))?1:-1))/3;
 for(const [A,B,C,D] of [[28,-4,1,-1],[112,8,4,2]]) {
  const f=new Set(),g=new Set(),unit=new Set(),im=new Set();
  for(let a=0;a<p;a++){
   const val=m(A*a**3+B*a);f.add(val);g.add(m((C*a**3+D*a)/2));
   if(a&&m(3*A*a*a+B))unit.add(val);
  }
  for(const a of unit)for(const c of g)im.add(m(a+c));
  if(f.size!==(p===7?p:I)||g.size!==I||im.size!==(p===5&&A===28?4:p))throw Error([A,p]);
  if(p===5&&A===28&&im.has(0))throw Error('tetra exception');
 }
}
```

## The omitted primes 2 and 3 are also locally unobstructed

Use the target equation divided by 3, so at these primes the singleton is the integer-valued polynomial \(T(c)=(c^3-c)/6\) or \(O(c)=(2c^3+c)/3\). Fix the center to \(a=1\), a unit; the bare contributions are 8 and 40. At 2 use \(c=2t\) for the tetrahedral law: \(T(2t)=(4t^3-t)/3\) is a permutation mod 2 with unit derivative everywhere. The octahedral polynomial \(O(c)\) itself has the same property. At 3 use \(c=3t\) for both: \(T(3t)=(9t^3-t)/2\) and \(O(3t)=18t^3+t\) are permutations mod 3 with unit derivatives. So every target lifts at both primes, now by the singleton alone. In CRT keep the singleton at the extra digit when substituting \(c=2t\) or \(c=3t\).

Consequently the five-slot congruence has solutions for every target modulo **every positive modulus**, with unit center except for tetrahedral targets divisible by 5 when the modulus includes 5. This is a congruence-only statement with \(Q\) divisible by the modulus. It neither imposes nor supplies a single archimedean height bound.
