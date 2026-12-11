# The shared-factor Pollock chart is soluble at every place in exactly four center classes

Cauchy, 2026-12-11. Follow-up to the [divisor-triple decoder](./cauchy_pollock_joint_divisor_triple_decoder_and_affine_clock_obstruction_20261211.md), [prescribed-center 3-adic image](./cauchy_pollock_joint_divisor_exact_prescribed_center_3adic_image_20261211.md), and [fixed-factor norm obstruction](./cauchy_pollock_fixed_center_factor_3adic_norm_and_information_20261211.md).

Put P_j(k)=2j+32259k+25k²−40k³ and G(k)=20k²−9k+1−32264. For a fixed integer m≥128, ask whether the two equations below have solutions for j=2 and j=4, with a **common W** but separate k,f,g:
```
Wfg=P_j(k),      m=W²+G(k)+f²+g².
```
Allowing a sign in the first equation is equivalent locally, by changing the sign of one radius; the parity condition at 2 is W+f+g even. Then the system is soluble over R and Z_p at every prime p if and only if **m=1,4,5,7 mod 9**. The common W can depend on the place. More strongly, for every prime p≥23 other than 546479 and every fixed unit W in Z_p, it lifts at every m in Z_p. At 546479, for each m at most two unit residues of W might fail the argument. No integer solution or Hasse counterexample is asserted.

## Odd primes p≥7

Reduce m,W modulo p and assume W is a unit. For either j set
```
A_±(k)=m−W²−G(k) ± 2P_j(k)/W.
```
If both are nonzero squares at any k mod p, hold that k and W fixed at chosen p-adic lifts and take their two p-adic square roots. Their half-sum and half-difference recover f,g. In particular this solves the actual common-W equations over Z_p, not two equations with separately chosen W.

Both A_± are cubics. If their product is a constant times a square over the algebraic closure, the two cubics have identical monic squarefree parts (retain precisely the odd-multiplicity roots). If the common part has degree three, the cubics are proportional. Their leading coefficients are opposite, so this would imply A_++A_− identically zero, impossible since its quadratic coefficient is −40. Otherwise the common part has degree one, with root α. Then P_j(α)=0 and m−W²=G(α).

Divide by k−α, and scale the resulting two quadratics so their leading coefficient is −40. They are Q±(W/2)L, where
```
Q=−40 k²+(25−40α)k+32259+25α−40α²,
L=−20k+9−20α.
```
For the common odd part to be degree one both quadratics must have zero discriminant. Subtract their two discriminant equations: since W≠0, this gives
```
(25−40α)(−20)−2(−40)(9−20α)=220−800α=0.
```
Thus α=11/40. The possible primes divide
```
1600 P_2(11/40)=14202054=2·3^4·29·3023,
1600 P_4(11/40)=14208454=2·13·546479.
```
At this α, the sum of the discriminant equations gives W²=−disc(Q)/100. At 3023 the candidate is 494, a nonsquare (Euler's criterion gives −1). At 546479, even if the discriminants can both vanish, there are at most two such residues W; for any m choose a unit outside them. The smaller two primes are treated by direct replay below.

For p≥107 outside the possible collision, let χ be the quadratic character with χ(0)=0. Expand (1+χ(A_+))(1+χ(A_−))/4 and use [Weil's multiplicative character-sum bound](https://www.math.toronto.edu/swastik/courses/finitefields-F23/polycharsum.pdf#page=5) on degrees 3,3,6. The sum is at least (p−9√p)/4. Removing the at most six roots of A_+A_− costs at most 3. The result is positive for p≥107. For 7≤p≤103 the exact replay below exhausts m,W,k modulo p. It checks that all m admit a common unit W, and that for p≥23 every unit W works. At the smaller primes the numbers of failing pairs (m,W) for this nonzero-square test are 20,22,8,4,6 for p=7,11,13,17,19 respectively. No claim is made about exceptional individual W in this smaller range.

## The remaining places

* At 3 the exact image is the previously proved four classes. The same W works simultaneously for both j and may depend on m.
* At 2 take W=1, g=1, f=P_j(k). All P_j(k) are even. The moment polynomial 2+G(k)+P_j(k)² is k+1 mod 2, with odd derivative for every k. Hensel solves each target, and W+f+g is even.
* At 5 take W=0; one may also use any fixed W divisible by 5 by the same nonsingular lifting argument. There is a unique root k mod 5 for each P_j since P_j(k)=2j+4k mod 5. Every moment residue is a sum of two squares modulo 5 after subtracting G(k), with at least one summand variable nonzero (for zero use 1²+2²). The product and moment gradients then have rank two: P_j' is a unit in the k column of the product equation, and one of 2f,2g is a unit in the moment equation.
* Over R use W=1 and k=0 for both j. The sum of squares m+32262 is larger than twice either positive product, so pick positive, distinct f,g for each branch.

For any finite collection of prime powers, the simultaneous local witnesses glue by CRT to a single residue for W and separate residues for each branch's k,f,g. This includes even parity if the modulus includes 2. In the [ordinary tournament seam sector](./cauchy_a000568_rigid_isometric_seam_cube_20261211.md), encode those residues by one-hot ports and use equality of the W ports as a shared read. The finite banks admit genuine shared assignments at every precision in the four classes. This is not a size bound for lifts, an integer equality, or a guarantee that resulting tetrahedral indices are positive. An exact integer overlap must use a coupling across places that respects these real height and quotient constraints.

## Three old archive transfers

* [August's pole-partition Hasse obstruction](https://github.com/eliottcassidy2000/math/commit/7b80f65cc73e82b7eec8ddd1488496ab69ae7d4c) suggests testing both the projected set and the scope of a claimed local obstruction.
* [July's Paley spectral flatness](https://github.com/eliottcassidy2000/math/commit/ae973e9c9888d777773b7ac3f187add3ca72f898) suggests pulling out a square-character correlation as a separate term. The exact possible square product is explicitly eliminated here rather than being assigned a generic Weil bound.
* [October's Leech deep-hole swap theorem](https://github.com/eliottcassidy2000/math/commit/a07781f84ba42b133138f7d8f1664bfe3fe3ae55) motivates checking exchange of the two reads before combining them: here the plus/minus discriminant subtraction removes the shared quadratic contribution and pins one possible root.

## Exact replay
```js
const R=(x,p)=>(x%p+p)%p, P=(j,k)=>2*j+32259*k+25*k*k-40*k*k*k;
const G=k=>20*k*k-9*k+1-32264;
const prime=p=>p>=2&&!Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0);
const pow=(x,n,p)=>{let a=1;while(n){if(n%2)a=a*x%p;x=x*x%p;n=Math.floor(n/2)}return a;};
for(const p of [13,29,3023,546479])if(!prime(p))throw Error("factorization");
if(2*3**4*29*3023!==14202054||2*13*546479!==14208454||
   pow(494,1511,3023)!==3022)throw Error("exceptional primes");
let checks=0;
const small=[];
for(let p=7;p<=103;p++)if(prime(p)){
  const sq=new Set(Array.from({length:p-1},(_,i)=>R((i+1)**2,p)));
  const reached=new Set;let misses=0;
  for(let w=1;w<p;w++){
    const inv=pow(w,p-2,p);
    for(let m=0;m<p;m++){
      const ok=[2,4].every(j=>{
        for(let k=0;k<p;k++){
          const t=m-w*w-G(k),d=2*inv*P(j,k);
          if(sq.has(R(t+d,p))&&sq.has(R(t-d,p)))return true;
        }
        return false;
      });
      if(ok)reached.add(m);else misses++;
      checks++;
    }
  }
  if(reached.size!==p||(p>=23&&misses!==0))throw Error([p,misses]);
  if(p<23)small.push(misses);
}
console.log({checks,small});
```
