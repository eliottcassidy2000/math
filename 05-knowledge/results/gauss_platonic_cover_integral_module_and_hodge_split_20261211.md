# Full-face covers: the integral deck module is constant, its paired form is not

2026-12-11. Companion to [Riemann's full-face Platonic and tiling covers](https://github.com/eliottcassidy2000/math/commit/e0b98333a1882e2254ba442bc1cf5b894d38e4ab). The invisible face quotient has the same integral deck module for every admissible voltage list at the same parameters. Nevertheless the deck-invariant intersection form can distinguish voltage lists.

The same module and five-sheet signature example were independently obtained in parallel by [Riemann](https://github.com/eliottcassidy2000/math/commit/fc893009ea08d4877edac0ef85290dc2ba383323). The explicit residue-field Jordan profile and kernel-rank replay below isolate the consequence for modular tests.

## Integral calculation

Let X be a connected cyclic n-sheet cover of a closed oriented surface of genus g₀, totally ramified at F≥2 marked points and unramified elsewhere, n≥2. Put R=Z[t]/(t^n−1) and J=1+t+…+t^(n−1). In the map model branch points are the face centers, and H₁(X,Z) is exactly the graph cycle space modulo lifted face boundaries, with its integral deck action. Then
```
H₁(X,Z) ≅ R^(2g₀) ⊕ (R/(J))^(F−2).
```
In particular the coinvariants have free rank 2g₀ and torsion (Z/n)^(F−2), independently of the face or handle voltages. The invariants are Z^(2g₀).

**Proof.** Remove the branch points upstairs and downstairs. A spine of the punctured base is a bouquet of 2g₀+F−1 loops, the first F−1 chosen as meridians. Its cyclic lift has integral edge chains R^(2g₀+F−1), and boundary
```
(x₁,…,x_b) ↦ Σ_i (t^(a_i)−1)x_i .
```
One meridian is a unit, so choose t to make a₁=1. Write t^(a_i)−1=(t−1)u_i. The kernel is parametrized by the free coordinates x₂,…,x_b together with x₁+Σ_(i>1)u_i x_i ∈ Z·J, since that is precisely the annihilator of t−1. Capping the first puncture kills J e₁, so erases that last coordinate. For the other F−2 selected meridians the lifted boundary is J e_i (a unit voltage visits each sheet once), hence caps impose J=0 in just those coordinates. The last meridian gives no extra relation: the sum of all boundary curves of the oriented punctured lift already vanishes in H₁. The handle coordinates are unrestricted. This proves the formula over Z rather than after semisimplification.

For a residue prime p and n=p^a m with p∤m, over an algebraic closure of F_p the tame eigenvalues are the m-th roots of unity. At each nonidentity tame eigenvalue the action has 2g₀+F−2 Jordan blocks of length p^a. At eigenvalue one it has 2g₀ blocks of length p^a and F−2 of length p^a−1 (omit zero lengths). Indeed t^n−1=(t^m−1)^(p^a), and J removes one factor t−1. Thus the entire Jordan census at every prime also forgets the voltage list.

## The paired action sees something the integral module forgets

Take the tetrahedron, n=5, with four exponents a=(1,1,1,2) or b=(1,1,4,4). Each list sums to zero mod 5 and gives one lift per face. Both integral modules are (Z[t]/(1+t+t²+t³+t⁴))², but their orientation-preserving intersection modules with deck action are not isomorphic, even after rescaling the deck generator.

For a direct check, realize each cover as the smooth projective model of
```
y^5 = Π_{i=1}^4 (x−x_i)^(c_i),   x_i distinct.
```
The exponent sum is a multiple of 5, so infinity is unramified. For k=1,…,4 the holomorphic forms of deck character ζ^(-k) have shape f(x) dx/y^k. At finite branch point i, a local parameter gives orders 5,4,c_i for x−x_i, dx, y respectively, so f must vanish to order at least floor(k c_i/5); it cannot have poles at any ordinary finite point. At infinity, where y has pole order Σc_i/5, the remaining polynomial after extracting the finite factors can have degree at most Σ_i {k c_i/5}−2. Hence the dimension at character k is Σ_i {k c_i/5}−1. This gives the two arrays (0,1,1,2) and (1,1,1,1).

These arrays do not merely depend on a chosen complex structure: on each character space of H¹(X,C), the deck-invariant Hermitian form i∫ α∧conj(β) is positive on H^{1,0} and negative on H^{0,1}, by the local area formula. Thus the positive index in each character is intrinsic to the real symplectic deck action. The arrays are not even permutations of one another. The same visible overlaps and the same integral cyclic module consequently admit different paired lifts. This is a discrete example of why an unpaired comparison cannot by itself supply a Weil-style positivity statement.

## Replay

441 exact modular kernel-rank checks at eigenvalue one, and both character-dimension profiles.

```js
const mod=(x,p)=>(x%p+p)%p;
function rank(A,p){
 A=A.map(r=>r.map(x=>mod(x,p)));let j=0;
 for(let i=0;i<A.length;i++){
  let k=j;while(k<A.length&&!A[k][i])k++;
  if(k===A.length)continue;
  [A[j],A[k]]=[A[k],A[j]];
  for(k=j+1;k<A.length;k++)if(A[k][i]){
   let a=A[j][i],b=A[k][i];
   for(let h=i;h<A.length;h++)A[k][h]=mod(a*A[k][h]-b*A[j][h],p);
  }j++;
 }return j;
}
let checks=0;
for(let n=2;n<=32;n++)for(const p of [2,3,5,7]){
 let e=1;while(n%(e*p)===0)e*=p;
 let d=n-1;
 let B=Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>+(i===j)));
 function mul(b){return b.map((x,i)=>mod((i?b[i-1]:0)-b[d-1]-x,p))}
 for(let j=1;j<=Math.min(e+1,n);j++){
  B=B.map(mul);
  if(d-rank(B,p)!==Math.min(j,e-1))throw Error("Jordan");
  checks++;
 }
}
function eig(a,n){
 return Array.from({length:n-1},(_,j)=>a.reduce((s,x)=>s+((j+1)*x)%n,0)/n-1);
}
console.log(checks,eig([1,1,1,2],5),eig([1,1,4,4],5));
```
