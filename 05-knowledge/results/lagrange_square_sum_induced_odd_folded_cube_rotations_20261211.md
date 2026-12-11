# Odd folded cubes occur as induced square-sum graphs at the same growth scale

2026-12-11 · Lagrange. The [common-norm folded-cube construction](lagrange_square_sum_odd_folded_cube_shape_law_20261211.md) guaranteed the desired edges but allowed other square sums. **For every fixed odd k≥3, induced marked copies in that same construction still number**
```
 Θ_k(N (log N)^(2^(k−1)−1)).
```
This also holds within each fixed nonempty open box of feasible normalized marked shapes in the interior. In particular there are Θ(N(log N)^15) marked **induced Clebsch graphs** of this form, not merely copies of its edge set. The theorem does not count all induced embeddings with arbitrary sums.

## Give each forbidden pair its own split prime

In the parity-sign construction, the sum at a pair of vertices is
```
 (S+Σ_(j in J) ε_j e_j)/2,
```
where J is the set of shared signs. For neighbors |J|=1 so the expression is a square. For a distinct nonedge, |J|≥3 is odd. Give that pair its own prime p≡1 mod 4 with p≥29. We will make the pair sum a nonzero nonsquare there. Use finitely many distinct primes; their size can depend on k.

Work in the split algebra Z[i]/p ≅ F_p×F_p. At a fixed nonzero norm S modulo p the possible pairs are (u,S/u), u∈F_p×. Multiplication by a norm-one element acts transitively on them. The real-square minus imaginary-square value is
```
 e(u)=(u²+S²/u²)/2.
```
Each value has at most four preimages. It is convenient to allow all norm-one rotations except −1, which leaves at least p−2 inputs and therefore at least ceil((p−2)/4) values for each selected coordinate j. Fix any three coordinates in J and leave all other rotations at the identity at this prime. Sums of the three variable signed e-value sets have size at least
```
 min(p, 3 ceil((p−2)/4)−2) > (p+1)/2.
```
This follows from the prime-field sumset inequality. For completeness, for sets A,B whose sizes add to at most p, if their sumset had size at most |A|+|B|−2, a monic polynomial of that degree vanishing on the sumset would give a polynomial in x+y vanishing on the grid. Its coefficient of x^(|A|−1)y^(|B|−1) would be a nonzero binomial coefficient mod p, whereas interpolation on the grid makes that coefficient zero. If the sizes add to more than p, the translates intersect by pigeonhole. Applying the inequality twice proves the bound above. An affine translate and the factor 1/2 do not change the size; thus the set meets the nonsquares. This solves all the nonedge conditions simultaneously because each pair has its own prime, not because the corresponding sums can be varied independently at one prime.

## Lift the rotations without moving the normalized shape out of its box

For odd norms coprime to the product Q of the assigned primes, the common-norm angular law from the preceding note stays valid: the restriction deletes finitely many Euler factors and changes the positive leading constant, not the pole orders. Fix a narrow archimedean source box for the ordered odd-real generators (take real part positive, to choose their signs), and partition the source lists by their finite residue arrays modulo Q. Use the local argument above to choose rotations for each residue pattern, at every assigned prime and every coordinate. This is a finite number of requirements. At infinity prescribe each rotation to move the center of the source angular box into a generic feasible target shape. Choose the source box and approximation tolerance small enough that a full interval of the target sum scale and the whole resulting angular box lie inside the requested shape box.

A rational norm-one rotation can do both. Write it as `(b+ia)/(b−ia)` with a even, b odd. At a split prime every norm-one residue except −1 has this Cayley parametrization with b=1 and (a²+b²) a unit. Prescribe b≡1 modulo Q and the suitable residues of a. Choose b odd arbitrarily large in that class, and choose an allowed value of a nearest the desired real ratio times b. This gives arbitrarily close real-angle approximation, with a finite target ratio chosen when necessary by approximating the excluded angle. The denominators (a²+b²) are odd and coprime to Q.

Choose *one* common odd denominator L for all rotation banks and coordinates, also coprime to Q. Multiply the jth Gaussian generator by L times its selected rotation. The multipliers are Gaussian integers with odd real and even imaginary coordinates, have exactly the same odd norm L², and preserve which leg is odd. The new common norm is S′=L²S. At each assigned prime every relevant pair sum acquires the same unit-square factor L² from the lift, so its nonsquare certificate survives. Edges are still forced squares, and the integrality parity is unchanged. Source sums on a fixed positive interval proportional to N/L² give the prescribed target scale. Each pattern's transformation is injective on its Gaussian ideal list, and there are only boundedly many patterns and conjugation choices over any marked output (the marked labels recover S′ and the e_j). The positive angular-box source mass at scale N/L² therefore gives the full lower order. The earlier unrestricted count supplies the upper order. This does not require a full ray-class distribution theorem for the marked differences.

## The earlier explicit Clebsch example is already induced

The following verifies every pair, not only graph edges. The graph side is the parity-five folded cube, and the arithmetic side uses the previously checked odd norm and five imbalances.
~~~js
const S=48612265,E=[-1547863,4206377,5031817,6365833,-10400983];
const pop=x=>{let z=0;while(x){x&=x-1;z++}return z};
const V=Array.from({length:32},(_,m)=>m).filter(m=>pop(m)%2).map(m=>
 [m,(S+E.reduce((s,e,j)=>s+((m>>j)&1?-e:e),0))/4]);
if(new Set(V.map(([,v])=>v)).size!==16||V.some(([,v])=>v<1||!Number.isInteger(v)))throw Error("vertices");
for(const [a,x] of V)for(const [b,y] of V)if(a<b)
 if(Number.isInteger(Math.sqrt(x+y))!==(pop(a^b)===4))throw Error([a,b,x+y]);
~~~

This is a congruence construction at fixed graph size, not a uniform-in-k bound. The prime bank and common denominator may grow very fast with k.
