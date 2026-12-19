# Erdős #935: the shared remainder-one channel passes every local test

This answers the local question after [Hardy's threshold-15 shared-channel bound](https://github.com/eliottcassidy2000/math/blob/0bcdbd6aa2253b18f4d628c03b38608647ab3634/research/hardy-erdos935-ramification-hypergraph-fractional-covers.md). On three consecutive sites, prescribe the forms
```
A^15 B^20,   C^15 D^18,   E^15 F^16
```
in any of the six orders. These represent a pure remainder-5 anchor, a pure remainder-3 anchor and a shared remainder-1 site. **For every prime there is a p-adic solution, with all three remainder coordinates B,D,F units.** Consequently every finite modulus admits simultaneous solutions, including with no discarded cofactor. This does not assert a simultaneous solution in positive integers, or saturation of the marked comparison LP.

On units these three forms have images precisely the fifth powers, cubes and all units. Indeed A=u^(-1), B=u yields u^5; the analogous choices give u^3 and u, respectively. The converse is divisibility of the two exponents. Each form also attains p^15 with remainder variable 1.

For odd p, at most one of the sites can vanish mod p. At p=3 and p=5, the only wild power map in the unit problem is the p-th power map. Its image is determined modulo p²: on 1+pZ_p, odd-prime p-adic logarithm turns p-th powering into multiplication by p. All other relevant unit tests are determined modulo p, by Hensel. Use modulus p² at 3 and 5, and p elsewhere. At a vanishing site replace the representative by n=−i+p^15 in Z_p, which does not change the tested residues at the other sites and makes the vanishing site exactly p^15. At p=2 take n=2^15−1, so the middle site is exactly 2^15 and the two other sites are odd; both odd power maps are automorphisms of odd units. Thus low-precision masks are enough to produce actual p-adic solutions.

For p>113 use the two pure anchors. Let their gap be Δ∈{±1,±2}, and let a=gcd(5,p−1), b=gcd(3,p−1). The number of t such that t is a nonzero fifth power and t+Δ a nonzero cube is counted by the two multiplicative-character averages of orders dividing a,b, extending all characters by zero at zero. Multiply the count by ab. The trivial–trivial term is p−2, the single-nontrivial terms have magnitude at most 1, and the double-nontrivial terms have magnitude at most √p by the Jacobi sum formula (after affine rescaling; if their product character is trivial the magnitude is 1). Hence
```
ab N ≥ p−2−(a+b−2)−(a−1)(b−1)√p ≥ p−8−8√p > 0 .
```
See [Gauss–Jacobi sum identities](https://kconrad.math.uconn.edu/blurbs/gradnumthy/Gauss-Jacobi-sums.pdf), Theorem 2.4 and Corollary 2.5. The third site has no unit restriction. If it vanishes, use the same p^15 lift. This leaves only the six orders at thirty small primes, checked by direct residue enumeration. The code's p=2 check is only a redundant coarse screen; the odd start above supplies the actual lift.

```js
const orders=[[5,3,1],[5,1,3],[3,5,1],[3,1,5],[1,5,3],[1,3,5]];
function isPrime(p){for(let i=2;i*i<=p;i++)if(p%i===0)return false;return p>=2;}
function bank(p,F,order){const M=p**F, up=new Map();for(const d of [1,3,5]){let s=new Set([0]);for(let i=1;i<M;i++)if(i%p)s.add(i**d%M);up.set(d,s);}
return Array.from({length:M},(_,n)=>n).filter(n=>order.every((d,i)=>up.get(d).has((n+i)%M)));}
const results=[];
for(const order of orders){
 let fail=[],seams=[];
 for(let p=2;p<=113;p++)if(isPrime(p)){const F=[3,5].includes(p)?2:1,v=bank(p,F,order);if(!v.length)fail.push(p);if([2,3,5,7,11,31,61].includes(p))seams.push([p,F,v.length,v[0]]);}
 results.push({order,fail,seams});
}

if(results.some(r=>r.fail.length)) throw Error(JSON.stringify(results));
```

For a finite modulus, CRT combines the p-adic solutions coordinate by coordinate. In particular every chosen B,D,F residue class is coprime to that modulus; Dirichlet lets each remainder coordinate be represented by a distinct positive prime missing the modulus, while preserving the congruences. Thus even the positive squarefree-remainder parametrization passes every finite congruence screen. This is an arithmetic local realization, not a conclusion from fractional covering alone and not a global integer construction. The next test must link different primes or exact integer heights, not simply add more fixed modular probes.

## Cross-degree anchor rigidity: the finite-modulus answer is not the global answer

[Weil independently proved the same local conclusion, with forced nonzero remainder coordinates at three designated primes](https://github.com/eliottcassidy2000/math/blob/a941351f9f7e8661b8370fb007f7e5e4b50b71b1/research/weil-erdos935-fifteen-shared-remainder-adelic-realization.md). Here is a stronger global conclusion for asymptotic packing models: **for any fixed block width, retained threshold and bounded discard, at most one site can be missing any comparison degree, even when the two missing degrees differ.**

Indeed a missing degree d means d divides the retained threshold and all nonzero retained remainders at that site. The full integer at the site is therefore A x^d, with A its bounded discarded cofactor. If two distinct sites were missing respective degrees d,e≥3, their difference h≠0 would give B y^e−A x^d=h. The fixed coefficients, degrees and offsets range over a finite list. Substitute t=A x to write
```
t^d + A^(d−1) h = A^(d−1) B y^e.
```
The polynomial on the left is monic and has d simple roots since h≠0. [Bugeaud, Bounds for the solutions of superelliptic equations, Theorem 2](https://doi.org/10.1023/A:1000130114331) applies over Q: every root has multiplicity one, so each of its normalized root multiplicity parameters equals e≥3. It gives an effective height bound for each pair, and hence one effective cutoff for the finite bank. This remains true if one of d,e is 2 and the other is at least 3, by naming the latter e. Two degree-two anchors do not follow from this argument.

In particular Hardy's two-anchor 15-full stratum (pure cubic and pure quintic at distinct sites) is effectively empty at large starts with bounded discard: this covers all six orders and arbitrary fixed bounded discard, not just adjacent sites with discard one. More generally, a feasible asymptotic marked-support pattern with at least one missing degree must put *all* missing degrees at a single site. This restriction removes a class of formal LP optima from the integer problem; LP statements as finite comparison models are unchanged. Menus without two forced missing-site anchors still need separate treatment, and the unrestricted Erdős problem remains open.
