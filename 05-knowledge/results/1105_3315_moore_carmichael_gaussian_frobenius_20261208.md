# Why 1105 and 3315 occur together: quadratic trace, tripling, named primes

This is the next carrier after the [5,11,15,33 four-way note](five_eleven_fifteen_thirtythree_frobenius_and_relays_20261208.md). It merges previously separate appearances in [Moore clocks](moore_binary_matrix_automata_20261203/README.md), [tournament pseudoprimes](tournament_pseudoprimes_camion_fermat_20261021.md), [Gaussian ancestry](../../01-canon/theorems/THM-3334-berggren-parabolic-spine-gaussian-collision-torsor.md), [Vitali shell transport](gauss_vitali_marked_shell_transport_20261208/README.md), and [Chan–Pak phase carry](chanpak_moonshine_prime_blocks_20261118/ORDERED_PHASE_CARRY.md). The coincidences are typed below; none proves existence of Moore(57) or unrestricted Chan–Pak.

## 1. The Moore calculation forces the factors, not just the total

In the capped matrix clock (degree bound d and order d²+1), a capped two-cycle is B,C with C=(d−1)I+J−B² and B given conversely by C. Neighbor positions disappear at rate three per triangle: tr(B³)= (d²+1)d−tr(BC). Since the symmetric matrices commute, on 1-perp the eigenvalues follow f(x)=q−x², q=d−1. A moving period-two eigenvalue pair sums to 1 and has discriminant 4q−3. Write the Moore spectral parameter as t=sqrt(4d−3), so this moving discriminant is
   4q−3 = t²−4 = (t−2)(t+2).
The two fixed eigenvalues are a=(t−1)/2, b=−(t+1)/2. If the two moving roots each have multiplicity k, and u,v are the fixed multiplicities, trace and dimension give
   u+v=d²−2k,
   t u = (t+1)d²/2 − d − (t+2)k.
Modulo odd t, 64k≡−15, hence t|k on the three legitimate odd Moore rails t=3,5,15. By the integer Frobenius norm, the squared change is 2k(t²−4) and also four times the number of lost edges. Thus k is even, and the first *formal* multiplicity is 2t. At it the first formal disappearing-edge and triangle counts are
   (t(t²−4)/3, t(t²−4)) = (5,15), (35,105), (1105,3315).
The Petersen 5/15 mode cannot fit: it would need 12 moving eigenvectors in the 9-dimensional nonconstant sector. Degree 7 allows only the indicated nonzero multiplicity for a capped two-cycle (by the triangle cap), but existence is not asserted. At d=57 this is the first spectral budget; existence is not asserted there either. A fixed Moore graph would have zero triangle and edge-change budgets.

At t=15 the off-center pair is literally 13,17 and the triangle factor is the center divided by three, 5. Thus
   1105=5·13·17, 3315=15·13·17.
The 13 and 17 come from the minimal polynomial of the moving eigenvalues, not fitted factors afterward. Both are 1 mod 4, as is 5. This explains *why this particular spectral ledger* has a three-split-prime Gaussian triangle side and a one-inert-factor edge side. Korselt's additional congruences are not automatic consequences of the spectral calculation: 35 on the preceding rail does not satisfy them.

## 2. Classical Fermat fails at the very place the tournament test is blind

An odd squarefree n coprime to 3 with λ(n)|(n−1) (prime or Carmichael) satisfies λ(3n)=λ(n). Since (3n−1)≡2 mod λ(n), at 3n the Fermat-passing units are **exactly the CRT sign choices**, one sign at each prime. Indeed a^(3n−1)=a² for every unit. Thus 5→15, 11→33 and 1105→3315 all follow a single rule. The pass fractions at the three lower endpoints are 4/8, 4/20, 16/1536, respectively. For 1105, λ=48 and n−1=48·23, from the periods 4,12,16; 3315 has the same λ, but exponent residue 2. In particular base 2 fails at all three lower endpoints. The ordinary tournament Burnside test from the previous archive (compare 2^binom(N,2) and 2^((N−1)/2)) also fails there: the exponent difference (N−1)²/2 is again 2 modulo λ(n), since n−1 is even. The base-2 order is 24 on both 1105 and 3315; its folded order is also 24, as the three local signs do not align at 12.

The stronger-looking Camion divisibility congruence is a *different invariant*. The archived criterion for odd squarefree N evaluates the strong-minus-circulant count D at N modulo p−1 for every p|N. Both r=1 and r=3 are zero classes. The CRT residues on the old primes move from 1 to 3; the new prime 3 has residue 1. Hence **all three tripled numbers still pass Camion**. The tuple is (1,3) at 15 and 33, but (1,3,3,3) at 3315. This is a proof for the whole coprime tripling family, not only the finite census. The three-cycle is invisible to that quotient, while individual unit bases detect the shift. Historically the first Carmichael 561 uses 11 and 17; the second 1105 uses 5 and 17.

## 3. The sign kernel is the right-triangle grid

For an odd squarefree N, sign choices modulo N up to global reversal are equivalent to unordered coprime factorizations N=uv. Attach to (u,v) the primitive triple with odd leg N and other two sides (v²−u²)/2,(v²+u²)/2. Therefore
   Fermat-passing units at 3n / simultaneous ±
is exactly the set of primitive triangles with odd leg 3n. Restriction forgetting the sign at 3 is two-to-one: attach the new prime to either factor before forgetting factor order. This upgrades 5→15 and 11→33 from a scalar tripling to a genuine two-sheet projection, and 1105→3315 upgrades four odd-leg presentations to eight.

If every prime of n splits in Z[i], fix a Gaussian conjugate pair above each prime. The same sign-address quotient also parametrizes the primitive hypotenuse presentations of n: choose a side of each Gaussian pair and identify overall conjugation, up to units. The bijection retains the prime-flip moves. At 1105, the three smallest split primes give the first fourfold primitive hypotenuse:
   (47,1104,1105), (817,744,1105), (943,576,1105), (1073,264,1105).
At 3315 inert 3 destroys *every* sum-of-two-squares representation, even though the odd-leg presentations double. The four hypotenuse states at 1105 are therefore the four points of the same sign square that is covered two-to-one by the eight surviving triangle legs at 3315. Gaussian shell 2210=2·1105 still exists (multiply by 1+i), so the nearest empty shell retaining all three named prime factors is 3315. In terms of the old Gauss/Vitali discussion, the 2210-unit squared-radius displacement is forced by retaining the names, not an imperfection of the algorithm.

The old t=3,5,15 Moore rails and the new u=3 leg rail must be distinguished. The preceding 5→11 step on u=3 was C→CA at v=5→11; 1105≡1 mod 6, whereas 5 and 11 are on v≡−1 mod 6. One needs the opposite signed address to place 1105 on that same affine clock. With Gaussian shell 65=5·13, the extra split factor 17 gives 1105=17·65; after adjoining 3, 3315=51·65, returning the old 65 and the Hoffman–Singleton matrix-presentation order 51, but those products alone do not identify either graph.

## 4. The old level-11 Frobenius sees seven become twenty-one inside 1105

Reuse π²+π+3=0 from X₁(11)/F₃. At 5, the Frobenius polynomial splits; at 13 and 17 its discriminant −11 is a nonsquare. Thus although 1105 is a Gaussian norm, it is not an Eisenstein norm or a norm in Q(sqrt(−11)): 13 and 17 are inert at odd exponent in the latter field (5 and 17 in the Eisenstein field). On E[13] and E[17] use the inert finite field F_l[π]. Direct reductions give
   π⁷=9 mod 13, projective order 7, actual order 21;
   π¹⁸=3 mod 17, projective order 18, actual order 288.
At 17 the projective order divides 18, but π⁶ and π⁹ are nonscalar; the scalar 3 has order 16. The 5-torsion has eigenvalues 1 and 3, hence full order 4. In particular the two (7/21) values occur as an actual projective/linear order pair, not Hamiltonian counts.

For 1105 the first extension admitting a Frobenius-stable cyclic subgroup of geometric points of order 1105 is F_(3^126) (lcm of 7 and 18); all points of E[1105] first become rational at F_(3^2016) (lcm of 4,21,288). The distinction is that a line can be fixed without its nonzero vectors being fixed. On the étale 3-kernel of V, π acts by −1. Consequently adjoining the 3-coordinate to make 3315 changes neither degree 126 nor 2016. All statements about 3-torsion here use the étale geometric points; no implicit claim of two geometric 3-coordinates in characteristic 3. In the CM level-33 form from the preceding note, both coefficients a_1105 and a_3315 vanish because 13 and 17 are inert. This is another real switch of arithmetic type, not a contradiction to persistence of the geometric phase clock.

## 5. Two other retained transports

* **Signed Collatz:** 1105 and 3315 both enter the old seven-cycle of 3x−1, and first merge at 49 (their different transients pass through 131 and 523 respectively). On 3x+1 the orbit from 1105 merges with the 15-tail at 23, whereas the orbit from 3315 merges with the 33-tail at 19 and later visits 11 and 5. These joins are exact, not a convergence claim for their neighboring integers.
* **Chan–Pak:** the old folded phase grammar uses G=1105 and a correction K−3Gz. Nearest-integer rounding gives the 3315 mesh and the radius bound floor(3315/2)=1657 for integral targets (since step size is odd). This is an actual phase transport between otherwise independently parameterized tapes, not global height selection. Its tripling is an increment in a marked coordinate, whereas the Moore tripling counts three disappearing edges per triangle, and the Gauss tripling introduces an inert prime.

The rule that survives all these translations is to keep a prime or port address and specify exactly which quotient you are taking: forget the extra 3-sign, and the triangle leg projects back; forget scalar phase, and 21 becomes 7 on E[13]; forget pointed line data, and Camion sees no defect from the same exponent residue that the classical Fermat test rejects.

## Replay
```js
const mod=(x,p)=>(x%p+p)%p;function pow(p){
let [a,b]=[1,0],o=0,proj=0,v=0;for(let i=1;i<=p*p;i++){[a,b]=[mod(-3*b,p),mod(a-b,p)];if(!proj&&b===0)proj=i;if(!v&&a===1&&b===0)v=i; if(v&&proj)break;}
return [p,proj,v];}
function pairs(n){let g=(a,b)=>b?g(b,a%b):a;
return Array.from({length:Math.floor(Math.sqrt(n))},(_,i)=>i+1).filter(u=>n%u===0&&g(u,n/u)===1).map(u=>[u,n/u]);}
function odd(n,e){let a=[],seen=new Set();while(!seen.has(n)&&a.length<100){a.push(n);seen.add(n);n=3*n+e;while(n%2===0)n/=2;}return [a,n];}
console.log([5,11,13,17].map(pow));console.log([1105,3315].map(n=>[n,pairs(n)]));console.log([1105,3315].map(n=>[n,odd(n,1),odd(n,-1)]));
```

Sources: [Carmichael and polygonal-variable context / Korselt](https://math.colgate.edu/~integers/v52/v52.pdf), [Gaussian factorization of the 1105 triangles](https://ericrowland.github.io/investigations/pythagoreantriples.html), [X₁(11) curve](https://www.lmfdb.org/EllipticCurve/Q/11/a/3). No novelty claim for classical Korselt, Gaussian factorization, or the previous Moore bounds.
