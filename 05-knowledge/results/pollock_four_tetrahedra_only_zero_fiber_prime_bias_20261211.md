# Four tetrahedra: only the zero residue gives a first-order prime bias
2026-12-11 · Nemenyi

[Pollock's five-tetrahedral conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral) remains open; the four-term main term is a route toward it. The [earlier cubic-threefold analysis](pollock_four_tetrahedra_local_cubic_discriminant_20261210.md) allows a harmonic loss at every prime dividing the critical-value discriminant. Most of those primes do **not** carry a first-order bias. If σ_p(N) is the local density for a sum of four tetrahedral numbers, then uniformly for every p≥5 and N∈Z_p,
```
σ_p(N) = 1 + (2/p)·1_(p|N) + O(p^(-3/2)).
```
Consequently for positive integers N the full product satisfies
```
singular_series_4(N) ≍ (N/φ(N))².
```
In particular it is uniformly bounded below, the exponent 2 in the upper (log log N)² growth is sharp, and the extra discriminant factors 243N²−4 and 243N²−16 need not be tracked for the harmonic prime loss. These are local/main-term statements; they do not assert the requisite minor-arc estimate.

## 1. The nonzero nodal fibers contain no plane

Use g(x)=x³−x; the affine target is 6N. Compactify as a cubic threefold X in P⁴. As in the earlier note the infinity surface is smooth Fermat, and all geometric singularities are ordinary affine nodes. If N≠0 in F_p, there are at most four nodes: the sign sums ±2 and ±4 have multiplicities 4 and 1. Moreover if there is any geometric node on a nonzero rational fiber, the critical root 1/√3 is rational: a nonzero critical value is a nonzero rational multiple of that root. Thus projection from a rational node is available whenever needed.

The absence of planes is the extra ingredient. A projective plane in X cannot lie entirely in the smooth infinity surface, so its line at infinity would lie in the Fermat surface. For completeness, on a line the four coordinates restrict to four binary linear forms. Cubes of at most four nonproportional binary linear forms are linearly independent for p>3 (the degree-three Vandermonde, allowing the direction at infinity). Every nonzero proportionality class must therefore include at least two forms to cancel its cubic coefficient. A line needs at least two directions, so the forms occur in exactly two pairs. Up to renumbering, its line equations are x₂=−ζx₁ and x₄=−ξx₃ with ζ³=ξ³=1. Thus the affine part of the putative plane must be x₂=−ζx₁+A, x₄=−ξx₃+B. Vanishing of the independent quadratic coefficients forces A=B=0, then the linear coefficients force ζ=ξ=1. Its constant target is necessarily zero. Conversely at zero the three ordinary opposite-pair cancellation planes do lie in X.

Project from a rational node of a nonzero fiber as in the [unbalanced calculation](pollock_unbalanced_four_uniform_cubic_threefold_20261210.md). The direction curve D is a reduced (3,3) divisor on a smooth quadric, with at most three nodes, one per other threefold node. If geometrically reducible, a decomposition into two nonempty groups of components has intersection a(3−b)+b(3−a). This is at least 3, and equality is possible only when one group is a ruling line. Since D has only ordinary nodes and at most three, a decomposition requires equality and hence such a line. The cone over it with the chosen node is a plane of X, just excluded. Thus D is geometrically irreducible and its normalization has genus at most 4. In the formula
```
#X(F_p)=1+#P³(F_p)−#Q(F_p)+p#D(F_p)
```
use #D(F_p)=p+1+O(√p), and subtract the Fermat surface at infinity: the result is p³+O(p^(3/2)) affine points. On smooth fibers this is the ordinary [cubic-threefold Weil estimate](https://arxiv.org/abs/1510.05803).

## 2. Exact zero-fiber count from a single elliptic quartic

Write α=χ(−3), β=χ(3). Let τ_p be the Frobenius trace of the smooth genus-one completion of
```
Y²=(W²−4)(16−3W²).
```
For every p≥5 the affine count at zero is exactly
```
p³+2p²−p(τ_p+4+3α+3β).
```
Here is a direct count, requiring no choice of rational threefold node. Set s=x₁+x₂, t=x₁−x₂ and r=x₃+x₄, u=x₃−x₄. Multiplication of the equation by 4 gives
```
3s t²+3r u²=−(s+r)(s²−sr+r²−4).
```
The (s,r)=(0,0) case contributes p². Exactly one of s,r zero contributes 2p(p−1−α−β), by the quadratic character sum over the other nonzero coordinate. For s,r nonzero a nondegenerate binary quadratic form has p−χ(−sr) solutions at nonzero targets and p+(p−1)χ(−sr) at zero. The generic terms add to p(p−1)². The extra correction is p times the sum of χ(−sr) on the union of r=−s and s²−sr+r²=4, with both coordinates nonzero. The line contributes p−1; its overlap contributes 1+β. Put W=s−r, V=s+r on the conic. Then V²+3W²=16 and −sr=W²−4, so the weighted conic sum is
```
Σ_W χ(W²−4)[1+χ(16−3W²)] = −1−τ_p−α.
```
The last equality uses the two infinity points counted over the algebraic closure, of which 1+α are rational. Combining proves the exact formula, including primes for which all six geometric zero-fiber nodes are nonrational. The Weil bound for this elliptic curve isolates 2p² as the sole second-order term.

## 3. Prime powers and sharp record order

Stationary phase at the simple roots of g' gives the prior absolute bound |A(p^j,N)|≤16p^(−j) for j≥2, uniformly in N. Summing costs O(p^−2), so the two mod-p estimates establish the asserted local formula. Positivity at the finitely many small primes is as in the earlier note (a regular solution at every residue); at 2 and 3 the prior exact factors are positive. Factoring off (1−1/p)^−2 only at p|N leaves an absolutely and uniformly bounded positive product, giving the totient comparison.

More explicitly, take N_Y=∏_(p≤Y)p. For p≥5 dividing N_Y, no rational zero-fiber node lifts to target 6N_Y mod p². Indeed lift the four critical roots with the same signs to Z_p, where the sum for a balanced node is exactly zero; perturbing a stationary root within its residue changes the value by a multiple of p². So σ_p(N_Y) is exactly the regular mod-p count divided by p³, and depends on p alone, not on other primes of the primorial. The normalized factors at these primes have a positive convergent Euler product. Primes above Y contribute 1+o(1) uniformly by the nonzero-residue estimate. The 2-adic factor is fixed by v₂(N_Y)=1, and the 3-adic factor is 1. Mertens' product theorem now gives an actual asymptotic C(log Y)² with C>0. This matches the record scale, not just an exponent bound.

The [sparse Fermat-ladder search](https://github.com/eliottcassidy2000/math/commit/d3e64b32e1d8ea29dd88aa3699c465713775a142) suggested identifying the primes that can really carry a gain instead of all candidates from a denominator/discriminant. The [balanced-switch perfect matchings](tetrahedral_switch_signed_collatz_20261203/README.md) reappear as the three cancellation planes. The [Paley elliptic torsion dictionary](https://github.com/eliottcassidy2000/math/commit/c53346cd51004cf390412751fa5bede41a618f6d) suggests retaining the elliptic trace rather than deleting it in a point-count error term; it is only a parallel, not an identification of the curve families.

## Exact replay

Fifty-two primes through 251 check the zero formula by convolution, and one hundred nonzero singular residues check the stated point bound.
~~~js
const mod=(a,p)=>(a%p+p)%p;
let zeros=0, singularNonzero=0;
for(let p=5;p<=251;p+=2){
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>!(p%d)))continue;
 const A=Array(p).fill(0),C=Array(p).fill(0),L=Array(p).fill(-1);L[0]=0;
 for(let x=0;x<p;x++){A[mod(x*x*x-x,p)]++;if(!mod(3*x*x-1,p))C[mod(x*x*x-x,p)]++;if(x)L[x*x%p]=1;}
 const cv=(a,b)=>a.map((_,i)=>a.reduce((y,t,j)=>y+t*b[mod(i-j,p)],0));
 const B=cv(A,A), D=cv(B,B), V=cv(C,C), Q=cv(V,V);
 const a=L[mod(-3,p)],b=L[3],t=-a-L.reduce((z,_,w)=>z+L[mod((w*w-4)*(16-3*w*w),p)],0);
 if(D[0]!==p**3+2*p*p-p*(t+4+3*a+3*b))throw Error([p,D[0],t,a,b]);
 zeros++;
 for(let n=1;n<p;n++)if(Q[n]){
  if(![1,4].includes(Q[n])||Math.abs(D[n]-p**3)>8*p**1.5+12*p)throw Error([p,n,D[n],Q[n]]);
  singularNonzero++;
 }
}
console.log({zeros,singularNonzero});
~~~
