# The critical overlap law for Erdős #699 rational addresses

**Proved for the address geometry, not a prime-supply theorem.** This resolves the critical-scale question in [Hardy's rational-strip census](https://github.com/eliottcassidy2000/math/blob/dd5c6c5cf28317ae573398ccee701f224add145a/05-knowledge/results/hardy_erdos699_rational_address_geometry_and_exact_one_prime_misses_20261211.md). An address for (n,j) is a reduced h/q in [0,1/2], q>0, with qj=hn−u and 2q+|u|≤y.

Sample (n,j) uniformly from X≤n<2X and 1≤j≤n/2. Use the per-row budget y=λ√n. For 0<λ<2 the number of addresses has support {0,1,2} for all sufficiently large rows and has limiting probabilities
```
 P(0) = 1 − (2S−I(S))/ζ(2)
 P(1) = (2S−2I(S))/ζ(2)
 P(2) = I(S)/ζ(2),    S=λ²/4,
 I(S) = ∫_(1−S)^S log(S/z) log(S/(1−z)) dz    for S>1/2,
 I(S) = 0                                     for S≤1/2.
```
At λ=2 every sufficiently large row is covered, as also for larger λ. The curve for coverage below 2 is strictly below 1: the square lattice has shortest sup norm 1, so continuity gives an open set avoiding any smaller box. For fixed global budget y=λ√X instead, the covered fraction tends to the integral of the per-row coverage C(λ/√t) against (2/3)t dt on [1,2]. This follows from the same bounded tests on dyadic subintervals and step approximation; thus for small fixed λ the number of covered points has leading coefficient 3/(2π²) times Xy², matching the subcritical count.

### The lattice and its overlap

Use the unimodular lattice (q,nh−qj)/√n, q,h in Z. A reduced address is exactly a primitive vector, taking the sign with q>0. The shortest vectors in the tested diamond cannot have q=0, since such vectors have length at least √n in the second coordinate. For 1≤j≤n/2, the constraint 0≤h/q≤1/2 is automatic: a fraction outside would have |u|≥n/2. The determinant-one linear transform (v,w)↦(v+w/2,−v+w/2) sends the diamond to the sup-norm square of half side s=λ/2. Symmetry j↔n−j, which reflects the diamond, makes the half-row census equivalent to the full-row census for this statistic up to O(1) columns per row.

For s<1, any two distinct primitive directions in the square give determinant ±1: the magnitude is positive and at most 2s²<2. In the basis of two such vectors v,w, a third would have coordinates ±1,±1 by the two determinant tests. Change signs to reduce to v+w. If v,w,v+w are in the square, each of the two coordinate pairs belongs to the hexagon |a|,|b|,|a+b|≤s. The maximum determinant of two points of this hexagon is s², as seen by pairing its six vertices. This is a contradiction. The determinant bound 2s² also forbids overlaps for λ<√2, and at equality overlaps have zero limiting mass. Minkowski (enlarge the square by arbitrarily small amounts then use lattice discreteness) gives a nonzero, hence primitive, vector at s=1 in every lattice. The first-overlap threshold is sharp even deterministically: n=2b², j=2b, addresses 0/1 and 1/b have costs 2b+2 and 2b, with ratio to √n approaching √2.

### Haar distribution and the double-address integral

For uniform primitive residues j mod n, the original unimodular lattices equidistribute by [Jana, Theorem 1](https://arxiv.org/abs/2104.07640), equivalently the d=1 projection of [Einsiedler–Luethi–Shah, Theorem 1.1](https://arxiv.org/abs/1901.03078). For fixed g=gcd(n,j), reduce to modulus n/g and apply a fixed determinant-one diagonal rescaling to the lattice at that smaller modulus. Haar measure is invariant under the rescaling and the fixed diamond-to-square map. The omitted g>G contribute at most O(X²/G) to the dyadic census, by counting pairs of multiples of g and summing over g. First let X→∞ and then G→∞. Norm-boundary events are Haar-null by the primitive Siegel formula, so weak equidistribution applies to the indicator tests.

If N counts primitive directions ignoring sign, the primitive Siegel formula gives E N=2s²/ζ(2). Since N≤2, it remains to compute E binom(N,2). Each pair gives four sign/order choices of determinant-one basis. Unfold on SL₂(R), in column coordinates det(v,w)=1, using the Haar measure δ(det−1) dv dw/ζ(2). The normalization can be obtained by first unfolding just the primitive first column: in w=w₀+t v the integer stabilizer gives t modulo 1, and comparison with the Siegel formula fixes the factor 1/ζ(2).

Since s<1 neither product in the determinant can reach 1 alone, so both products must contribute positively. There are four sign patterns. One has v=(a,b), w=(−c,d), with a,b,c,d positive and at most s; the constraint is ad+bc=1. The density in z of the product ad under ambient Lebesgue area is log(s²/z) on 0<z<s², by integrating da/a from z/s to s. The other product gives log(s²/(1−z)). Integrating z between 1−s² and s² and canceling the four sign patterns against the four descriptions of a pair gives E binom(N,2)=I(S)/ζ(2). This gives all three probabilities. As S→1 the integral tends to ∫₀¹ log(z)log(1−z) dz=2−ζ(2), also consistent with full coverage.

### Replay and scope

For λ=1.8 on 1500≤n<3000, the exact double-address proportion was 0.06022706, against the limiting 0.06037973. The observed uncovered fraction was 0.07569349, compared with 0.07553782. Four cutoffs and 6,747,000 point-cutoff observations were tested. The resulting geometric threshold does not force a large prime on a marked numerator offset at these address budgets, and the full conjecture is not claimed.

```javascript
// Execute as the body of a nullary function.
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function predicted(l){
 const S=l*l/4, z=Math.PI*Math.PI/6;
 if(S<=.5)return [1-2*S/z,2*S/z,0];
 if(S>=1)return null;
 let I=0, N=20000;
 const d=(2*S-1)/N;
 for(let i=0;i<N;i++){const t=1-S+(i+.5)*d;I+=Math.log(S/t)*Math.log(S/(1-t))*d;}
 return [1-(2*S-I)/z,(2*S-2*I)/z,I/z];
}
function census(X,l){
 let counts=[0,0,0],total=0;
 for(let n=X;n<2*X;n++){
 const Y=Math.floor(l*Math.sqrt(n)), a=new Uint8Array((n>>1)+1);
 for(let q=1;2*q<=Y;q++){
 const R=Y-2*q;
 for(let h=0;2*h<=q;h++)if(gcd(h,q)===1){
 const A=Math.max(1,Math.ceil((h*n-R)/q)),B=Math.min(n>>1,Math.floor((h*n+R)/q));
 for(let j=A;j<=B;j++)a[j]++;
 }}
 for(let j=1;j<a.length;j++){if(a[j]>2||l<=Math.SQRT2&&a[j]>1)throw Error([n,j,a[j]]);counts[a[j]]++;total++;}
 }
 return {X,l,total,observed:counts.map(c=>c/total),predicted:predicted(l)};
}
return [1,1.5,1.8,1.95].map(l=>census(1500,l));
```
