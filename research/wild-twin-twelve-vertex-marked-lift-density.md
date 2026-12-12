# One in 217 even Schur targets lifts in a mixed twelve-vertex chart

**Dec 12, 2026.** In the simultaneous twin-swap chart on twelve vertices, fix the odd representative matrix A *exactly*. Fix the binary idempotent seed whose rank-two image is one symplectic plane away from the paired balance vector. Sample the normalized Schur target R uniformly in the lattice of **even balanced alternating** matrices. Then its exact Haar probability of a lift with this seed is
```
1/217 = (1/31)(1/7).
```
The two factors test different data: splitting the four free coordinates at the required binary plane, then lifting that plane against the balance vector. If we impose that the target also kills a fixed symplectic partner of the balance vector, the second test disappears and the probability is 1/31. This does not sample over admissible A with only its mod-4 seed fixed.

## Use the projector criterion, then remove the balance plane

Use [Hadamard's projector criterion](https://github.com/eliottcassidy2000/math/commit/17effe647fec33eabc5d45a44a54d2c01273dd56) for X−X²=A⁻¹R. Write A⁻¹R=2L. Since the lattice has no 2-torsion, the projector commutes with L exactly when it commutes with 2L.

Split the six-coordinate alternating lattice as (e,f) ⊕ W₁ ⊕ W₂, where e is the all-ones balance vector, ⟨e,f⟩=1, and W₁ and W₂ are symplectic planes. The seed projector is identity on W₁, zero elsewhere. Write W=W₁⊕W₂. Self-adjointness and L e=0 force
```
L f = w,         L x = Kx + ⟨x,w⟩e  for x∈W,
```
where w∈W and K is self-adjoint on W. These are independent Haar coordinates, by the linear bijection from balanced alternating targets to (K,w).

The image of a lifting projector is an invariant symplectic plane V, orthogonal to e and reducing to W₁. Its projection U to W is an integral symplectic plane reducing to W₁: the map is an isomorphism onto a direct summand by the reduction, and preserves the pairing because vectors in e-perp have no f-coordinate. Thus V is the graph of an even linear functional λ:U→Z₂ along e. Conversely any such graph is unimodular symplectic. Its orthogonal complement also stays invariant under L by self-adjointness. Hence the required tests are
```
K U ⊂ U,          λ(Kx) = ⟨x,w⟩  (x∈U),          λ ≡ 0 mod 2.
```

## Splitting test on four coordinates

Each diagonal plane block of K is a scalar because a self-adjoint map in a symplectic plane over Z₂ is scalar. Thus in compatible plane coordinates write K=[a I, B; B*, b I], with the independent coordinates a,b and the four entries of B; the adjoint B* is the adjugate of B. Let δ=b−a and v₂(B) be the minimum entry valuation. Outside the measure-zero case δ=B=0, the required plane U exists exactly when
```
v₂(B) > v₂(δ).
```
For necessity subtract aI and divide by the highest common power of two of δ and B. If v₂(B)≤v₂(δ), the resulting reduction has a nonzero map from W₁ into W₂, violating invariance of the prescribed reduction. For sufficiency the reduced normalized operator is diagonal with eigenvalues 0 on W₁ and 1 on W₂. Hensel's coprime factorization yields a self-adjoint spectral projector onto the first branch, giving U. This U is unique: another commuting projector also commutes with the spectral projector, and on each summand is idempotent with reduction I or 0. Each such idempotent must be I or 0, respectively.

For Haar a,b,B the probability is the geometric sum
```
Σ_(j≥0) 2^(−j−1) · 2^(−4(j+1)) = 1/31.
```
At finite precision 2^n the quotient-only compatibility probability is 1/31+(30/31)·2^(−5n), counting the jointly zero δ,B residues (which always have a compatible lift to the quotient). This distinction matters before claiming a coherent balanced lift.

## The missing balance test

On the selected plane U the restriction K|U is a scalar c. The graph equation is solvable exactly when the functional x↦⟨x,w⟩ on U is divisible by 2c (when c=0 require the functional to vanish). Conditional on the successful splitting, c is Haar uniform: the plane U depends only on δ,B, and changing the common scalar a while fixing δ,B translates c by the same amount. The two coordinates of the functional are Haar independent conditional on K because projection of w onto the unimodular summand U is surjective. This adds the independent conditional probability, averaged over c,
```
Σ_(j≥0) 2^(−j−1) · 2^(−2(j+1)) = 1/7.
```
Multiplication gives 1/217. When w=0 the balance equation is automatic and only the 1/31 test remains. The result is for Haar targets in one marked mixed chart and odd 2-adic weights, not for the discrete sign palette or an absolute shtuka.

## Exact replay

Enumerate the finite graph equation B*+δX−XBX=0 with X even to test the splitting criterion, and independently replay the two-coordinate balance division:
```js
const mod=(x,N)=>(x%N+N)%N, mul=([a,b,c,d],[e,f,g,h])=>[a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h];
function has(N,delta,B){
 const C=[B[3],-B[1],-B[2],B[0]];
 for(let a=0;a<N;a+=2)for(let b=0;b<N;b+=2)for(let c=0;c<N;c+=2)for(let d=0;d<N;d+=2){
  const X=[a,b,c,d],D=mul(mul(X,B),X);
  if(D.every((v,i)=>mod(C[i]+delta*X[i]-v,N)===0))return true;
 }
 return false;
}
let seed=95137;function next(N){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>12)%N;}
let graph=0,graphC=0;
for(const N of [2,4,8]){
 const vr=x=>{let j=0;while(2**j<N&&x%2**(j+1)===0)j++;return j;};
 let passed=0;
 for(let j=0;j<N**5;j++){
  let x=j,d=x%N;x=Math.floor(x/N);
  let B=[];for(let z=0;z<4;z++){B.push(x%N);x=Math.floor(x/N);}
  let vb=Math.min(...B.map(vr)),vd=vr(d);
  const ok=vb>vd||vb===vd&&2**vb===N;
  if(ok)passed++;
  if(N<=4||j%13===0){if(has(N,d,B)!==ok)throw Error([N,d,B]);graph++;}
 }
 if(31*passed!==N**5+30)throw Error("density");
 for(let j=0;j<800;j++){
  let c=next(N),w=[next(N),next(N)],found=false;
  for(let x=0;x<N;x+=2)for(let y=0;y<N;y+=2)if(mod(c*x-w[0],N)===0&&mod(c*y-w[1],N)===0)found=true;
  let g=2**Math.min(vr(c)+1,Math.log2(N));
  if(found!==w.every(t=>t%g===0))throw Error("graph offset");graphC++;
 }
}
console.log({graph,graphC});
```
