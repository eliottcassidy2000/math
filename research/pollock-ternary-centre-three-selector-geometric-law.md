# The three ternary selectors for seven octahedra have a coupled size law

Let O(x)=(2x³+x)/3. The [three-pair octahedral chart](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/pollock_octa_distinct_prime_centres_large_sieve_20261210.md) writes
```
N=6O(a)+4a(u₁²+u₂²+u₃²)+O(r).
```
[Euler's odd-axis obstruction](https://github.com/eliottcassidy2000/math/blob/cdc6061ea3327137debcb4ae8cfdc1f9c9b9b00c/research/pollock-octahedral-odd-axis-shared-holes.md) makes a=3^s attractive because the unpaired congruence is onto. This does not make the chart onto in physical range. We compute the exact limiting selector success rate even at the **most generous** archimedean band for a single such center.

Near N=16a³, fixed modulo four and averaging across any interval of width H with a≪H≪a³ in the sense H/a→∞ and H/a³→0, the necessary selector succeeds on limiting fractions
```
0.512096..., 0.541848..., 0.524137..., 0.512096...
```
according to a phase indexed by the target's mod-four condition and the parity of s. No test on the three squares has yet been imposed. Thus approximately half the targets already fail at the singleton; this result does not exclude a different center or any unrestricted seven-term representation. [Brady's theorem](https://arxiv.org/abs/1509.04316) supplies the separate unconditional sufficiently-large result.

## Full register: the three roots are pairwise uniform but close a cycle

Put Q=3a=3^(s+1). The congruence for r modulo a is 2r³+r≡3t mod Q with t=N mod a. It has exactly one root x_i modulo Q in each class i modulo 3: every class solves at the first level and the derivative 6x²+1 is a unit. The roots are distinct modulo 3, so division by their monic linear factors gives the cubic factorization in Z/Q. Their sum is zero modulo Q. The separate mod-four condition fixes r≡b modulo 4, where b=N−6O(a) mod 4 because O(r)≡r mod 4. Name the three possible physical selectors by r_i=b+4y_i with 0≤y_i<Q and
```
4(y₀+y₁+y₂)+3b ≡ 0 mod Q.
```

For uniformly varying t modulo a, **any two** normalized y_i/Q converge jointly to uniform distribution on the unit torus. Here is an elementary proof, with no independence assumption at the third port. Fix two distinct branch labels i,j. Given y in its first mod-three class, x=b+4y, the second root z=b+4v is the unique root in class j on the conic 2(x²+xz+z²)+1=0. The derivative in z is a unit, since x≠z modulo 3. Thus v is a 3-adic analytic function of y on the marked class, compatible with its finite quotients, and uniform t gives uniform y on that class. To check a fixed nonzero Fourier character (h,l), split y into its residue modulo 3^ceil(n/2) and its remaining digits, n=s+1. Linearize h y+l v(y) within each such coset modulo 3^n; the sum over the remaining digits vanishes unless the derivative is zero modulo 3^floor(n/2). For l=0 and h≠0 this is eventually impossible. Otherwise v′(y)=−(2x+z)/(x+2z), so vanishing over Z₃ imposes the nonzero linear equation (h−2l)x+(2h−l)z=0 on a nondegenerate conic. There are at most two solutions. The measure of derivative-zero residues therefore tends to zero, giving equidistribution by the Fourier criterion.

The third selector is not independent: on the unit torus, the limiting register is (x,y,κ−x−y), with x,y uniform and
```
κ = [(3b Q⁻¹) mod 4]/4
```
on either fixed parity of s (the exact phase differs by −3b/(4Q)). The closure is analogous to keeping a marked odd cycle rather than replacing its three comparisons by independent bits. It is a relation among actual selectors, not an identification of octahedral integers with Moore vertices.

## Sharp necessary size-window probability

For a limiting interval I in the normalized selector coordinate y_i/Q, of length h<1/3, inclusion–exclusion gives the exact limit
```
probability of at least one selector in I =
3h − 3h² + area{(x,y)∈I² : (κ−x−y) mod 1 ∈ I}.
```
The first two terms come from one- and two-branch equidistribution. The last comes from the marked sum and is not h³. For I=[0,h], write F(t)=[(t)_+²−2(t−h)_+²+(t−2h)_+²]/2. Then the area is Σ over integers j of F(κ+j)−F(κ+j−h). Endpoints of the triangle slices have measure zero, so varying o(1) endpoints and a finite choice of b do not affect the result.

The necessary real inequalities for positive paired indices are
```
6 O(a)+O(r) ≤ N ≤ 6 O(a)+12 a(a−1)²+O(r).
```
At limiting normalized height N/a³=x the possible r/a lie in
```
[(3(x−16)_+/2)^(1/3), (3(x−4)/2)^(1/3)]
```
for x≥4, ignoring vanishing endpoint errors. Its greatest length is 18^(1/3), reached at x=16: the length increases up to that value and decreases thereafter by concavity. Thus at x=16 take h=18^(1/3)/12 in the area formula to get the four probabilities above for κ=0,1/4,1/2,3/4. More generally the area term is at most 3h²/4: at h<1/3 only one lift of κ can contribute, and the maximal length-h slice of the triangular sum density is centered. Hence **any fixed normalized height band shrinking to a point** for a pure ternary center has limsup selector success at most 3h_max−9h_max²/4<0.548. The other half of the problem is not a square-test failure; the singleton is outside the necessary size window.

Because the N-window has length ≫a, restricting to one class modulo four still samples every t modulo a asymptotically uniformly. This is why the limiting probability measures actual integers in the band's necessary test, not a moduli average with a phase chosen after the fact.

The [Paley 3→27 completion atlas](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/paley27_moore_seven_pyramidal_pollock_20261209.md) suggested keeping all three marked branches of a ternary register. The [square-box height law](https://github.com/eliottcassidy2000/math/blob/26a8f8e7e6ad3528392022a39c12a8bd450087a5/research/pollock-moore-two-three-direction-square-box-height-law.md) controls the distinct three-square side after the selector is chosen. The [hub common-word law](https://github.com/eliottcassidy2000/math/blob/8a5014cf29a58fe758923ffaa06010b5b5430fdb/research/gilbreath-hub-near-capacity-physical-word-gluing.md) suggests fixing the physical witness before turning a residue count into a transfer. The obstruction here specifically identifies where a second moving smooth center would have to compensate, and why its coverage cannot be modeled as independent without a new joint argument.

## Exact finite replay

Check each complete selector fiber, its retained sum condition, and count the physical ports at the maximal window. Only integer comparisons decide membership.

```js
function run(s,b){
 const a=3**s,Q=3*a,T=Array.from({length:a},()=>[]);
 const mod=(n,m)=>(n%m+m)%m;
 const count=[0,0,0,0];
 for(let y=0;y<Q;y++){const x=b+4*y;T[mod((2*x**3+x)/3,a)].push(y);}
 for(const row of T){if(row.length!==3||(4*row.reduce((u,v)=>u+v,0)+3*b)%Q!==0)throw Error([s,b,row]);count[row.filter(y=>(b+4*y)**3<=18*a**3).length]++;}
 return count;
}
const A=[0,1,2,3].map(b=>run(8,b));
if(JSON.stringify(A)!=="[[3186,2451,924,0],[3000,3020,344,197],[3114,2675,692,80],[3178,2468,915,0]]")throw Error(JSON.stringify(A));
console.log(A);
```
