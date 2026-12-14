# The center-23 palette bound is exact for actual periodic integer banks

The [all-moduli congruence bound](https://github.com/eliottcassidy2000/math/blob/032027b89df05fbaa7bea078a99ff4d42a8bb9dc/research/square_sum_center23_exact_all_moduli_palette_20261214.md) at center 23 is 4183/5390. This is also the **exact maximum density of a periodic or eventually periodic independent integer port bank** at center 23, not merely a maximum for banks supplied with a certificate. The new ingredient is an integral realization theorem for a named pair of root residue classes. The result does not bound nonperiodic banks.

## A finite local test for an actual conflict

Let C be odd, squarefree, congruent to 3 mod 4, with every prime factor congruent to 3 mod 4. Set D=2C. For classes a₀,b₀ modulo any m, put
```
N = lcm(2m, 8, C²).
```
Then the pair of classes contains arbitrarily large positive distinct roots a,b with a²+b²−D an integer square **if and only if** there is a solution a²+b²−z²=D mod N with a≡a₀, b≡b₀ mod m. In the affirmative case there are even Ω(√M) disjoint conflicts with both roots comparable to M and at most M, with constants depending on the named classes.

Encode a triple by the integral trace-zero matrix
```
T = [ b     a+z ]
    [ a−z  −b  ],       T²=D I.
```
The base triple (C,1,C−1) gives T₀ with lower off-diagonal entry 1. Over Z/pⁿ, any T whose reduction is nonscalar has a cyclic vector: select a basis (v,Tv) modulo p and lift. Its matrix in that basis is the same companion matrix as for T₀. All local choices here are nonscalar: for odd unramified p, D is a unit; at odd ramified p, the precision is at least p², so a scalar trace-zero reduction would force T≡0 mod p and D≡0 mod p²; at 2 the lower off-diagonal is odd as shown below.

The determinants of the centralizing units of T₀ are the unit norms x²−Dy². This follows directly in the cyclic basis: a centralizing matrix is determined by its first column and is xI+yT₀. At odd unramified p the norm is onto: mod p it is the product in the split case or the norm of F_(p²) in the inert case. Lift the ratio of the desired unit and the resulting norm by a scalar square root of a unit congruent to 1 modulo p. At odd ramified p the norms are exactly the units that are squares mod p, again by lifting scalar square roots.

The apparently missing determinant class can be repaired by changing only the **sign of z** locally, leaving the requested a,b classes alone. At odd ramified p use e₁ as cyclic vector when a−z is a unit, giving determinant a−z for the basis (e₁,Te₁); otherwise e₂ gives determinant −a−z. If both a−z and a+z are units, their product is −b² mod p and hence a nonsquare. If exactly one is a unit, changing z negates the determinant furnished by these two basis choices. They cannot both vanish mod p. Since p≡3 mod 4, exactly one sign makes the conjugator determinant a norm.

At 2 the defining equation gives a,b odd and z≡2 mod 4. The unit norms x²−Dy² are precisely the units congruent to 1 or 3 modulo 8: for the converse use y=0 or 1 and the square-root criterion for an odd unit modulo a power of 2. Here both signs let us use e₁, with determinant a∓z. Those two values differ by 4 modulo 8, so changing the sign again switches norm cosets. The reference basis at T₀ has determinant 1 at all primes.

Thus for each prime power in N choose the sign when needed and correct the conjugator by a centralizing unit so its determinant is exactly 1. CRT gives one SL₂(Z/N) conjugator. It lifts to SL₂(Z): over each local ring row elimination with elementary matrices works because some entry of the first column is a unit, and unit diagonals of determinant one are products of elementary matrices. Use CRT on their elementary parameters. Integral conjugation of T₀ by that lift supplies a genuine integral trace-zero matrix, with off-diagonal entries of the same parity since it agrees with the target modulo 2. Halving their sum and difference yields integral a,z. The extra 2 in N guarantees the requested precision for a after halving; b is an unscaled diagonal entry.

## Make the witnessed edge positive, balanced, and repeatable

For the bilinear form B associated with x²+y²−z², let V=(u,v,w) be an integral Pythagorean null vector, and W=(v,−u,0). As in the [balanced polynomial conflict construction](https://github.com/eliottcassidy2000/math/blob/418e139b8907fc757116f31a416e785288ce525c/research/square_sum_port_conflicts_linear_rigidity_quadratic_families_20261214.md), the transform
```
X(t) = X + t A W − (t B(X,W) + w² A t²/2)V,   A=B(X,V)
```
preserves the norm of X and, for t divisible by 2m, its residue mod m. To get the required signs, take a future-pointing integral null vector V₀ with B(X,V₀)<0, not parallel to V₁=(3,4,5). Such a rational direction exists because X is spacelike, and rational points are dense on the circle. A large transform in direction V₀ yields X′ whose leading term is a positive multiple of V₀. Since B(V₀,V₁)<0, this ensures B(X′,V₁)<0. Now transform in direction V₁. The first two coordinates become eventually positive, strictly increasing quadratics in ratio 3:4. Taking the allowed t in a short interval near a constant times √M puts the two coordinate ranges in disjoint bands below M. The resulting Ω(√M) conflict edges use disjoint endpoints in the original named classes.

## Consequence for periodic banks

Take the eventual period m. If the pullback of its selected root residues to modulus N in the local test were not a certified palette, some selected pair would have the square residue in that test. The positive balanced family would then give true conflicting port labels arbitrarily far out in the periodic bank, also when both root classes are the same. Therefore the pullback **is** certified, with unchanged density. Conversely a certified bank is already an actual periodic independent bank. At C=23 the published finite certificate attains 4183/5390, so the bounds agree. More generally the two suprema agree for all centers covered by the test. Even deleting o(√M) roots through M cannot rescue a periodic bank whose certified test fails. This does not equate modular density with the optimum over nonperiodic banks.

## Exact finite sign audit

This checks the local determinant switch in 16,320 dyadic states and 443,160 odd ramified states, including a center with multiple ramified primes.

```js
const mod=(x,n)=>(x%n+n)%n;
let dyadic=0,ramified=0;
for(const C of [3,7,11,19,23,231]){
 for(const n of [8,16,32,64]){
  const roots=Array.from({length:n},()=>[]);
  for(let x=0;x<n;x++)roots[x*x%n].push(x);
  const norm=new Set();
  for(let x=1;x<n;x+=2)for(let y=0;y<n;y++)norm.add(mod(x*x-2*C*y*y,8));
  if([...norm].sort().join()!=="1,3")throw Error("dyadic norm");
  for(let a=0;a<n;a++)for(let z=0;z<n;z++)for(const b of roots[mod(2*C+z*z-a*a,n)]){
   if(!(a%2&&b%2&&z%4===2)||norm.has(mod(a-z,8))===norm.has(mod(a+z,8)))throw Error([C,n,a,b,z]);
   dyadic++;
  }
 }
 for(const p of [3,7,11,19,23].filter(p=>C%p===0)){
  const n=p*p, roots=Array.from({length:n},()=>[]);
  for(let x=0;x<n;x++)roots[x*x%n].push(x);
  const squares=new Set(Array.from({length:p-1},(_,i)=>(i+1)**2%p));
  function determinant(a,z){return mod(a-z,p)||mod(-a-z,p);}
  for(let a=0;a<n;a++)for(let z=0;z<n;z++)for(const b of roots[mod(2*C+z*z-a*a,n)]){
   const d=determinant(a,z),e=determinant(a,-z);
   if(!d||!e||squares.has(d)===squares.has(e))throw Error([C,p,a,b,z]);
   ramified++;
  }
 }
}
if(dyadic!==16320||ramified!==443160)throw Error("census totals");
```

## Addendum: the exact fully marked sign test at every odd squarefree center

The concurrent [Hilbert-symbol construction](https://github.com/eliottcassidy2000/math/blob/c93e74aa453486410304f3bed4396507bea69795/research/square_sum_center23_periodic_port_banks_local_global_20261214.md) achieves root-only lifting whenever there is an odd-valuation repair prime. The matrix method also gives an elementary exact test when **all three** local marks are prescribed, at every positive odd squarefree C. Keep the same N and prescribe a trace-zero matrix T modulo N from local triples satisfying T²=2C I. The exact test below characterizes realization of that whole matrix modulo N (hence the marked triples at the original precision). As usual, choose N with one extra dyadic digit when translating from matrix entries to the two halved coordinates.

At each prime p dividing 2C choose a local cyclic vector v and put d_p=det(v,Tv), a unit. At odd p|C mark ε_p=(d_p/p). At 2 put ν equal to the number of primes p|C with p≡3 mod 4, and mark ε₂=(2/d₂)(−1/d₂)^ν (the two characters are taken modulo 8 and 4). These are independent of the cyclic vector: a change of cyclic vector is a centralizing unit, whose determinant is a norm. At 2 the norm residues are {1,7} when C≡1 mod 4 and {1,3} when C≡3 mod 4, precisely the respective kernels of ε₂. **A marked matrix lifts if and only if ε₂∏ε_p=+1.**

For necessity, if T is integral choose one integral v by CRT that is cyclic at every bad prime. Its determinant d=det(v,Tv) is prime to 2C. After removing a common divisor of the coordinates of v, d changes by a square. Any inert odd prime dividing the remaining determinant would give a nonzero eigenvector of T modulo that prime, impossible since T²=2C I and 2C is a nonsquare there. Hence the real quadratic character (8C/d) is +1. Quadratic reciprocity spells this out as exactly ε₂∏ε_p. The formula also holds for negative d, since the discriminant is positive.

For sufficiency, choose a positive prime ℓ outside the modulus by Dirichlet with residues modulo 8 and the odd primes of C realizing the specified signs. The product test and quadratic reciprocity make 2C a square mod ℓ. Choose an odd b with b²≡2C mod ℓ and set d=ℓ, e=(2C−b²)/ℓ, a=(d+e)/2, z=(e−d)/2. This is an integral seed with lower off-diagonal ℓ and the prescribed determinant signs. For each p|N conjugate from this seed to the local target: the relative determinant sign is trivial at bad primes by construction, and at the good odd primes the norm map is onto. The same norm correction and integral SL₂ lift now preserve the entire marked matrix. The balanced parabolic transforms preserve the corresponding triple marks as well if their parameters are multiples of 2N. Thus a realizable marked pair yields the same Ω(√M) disjoint conflict matching. No prime-distribution estimate beyond a prime in a reduced progression is needed for this existence result.

For root-only classes one may change the local sign of z at any p≡3 mod 4 dividing C; this flips that one factor. If there is such a prime, exactly half of the admissible fully marked matrix states over each fixed admissible root pair have the right sign, by the sign-flip involution. The root-only obstruction disappears but not every marked triple lifts. If all odd primes dividing C are 1 mod 4, a surviving sign obstruction is possible, as the linked center-5 example shows.
