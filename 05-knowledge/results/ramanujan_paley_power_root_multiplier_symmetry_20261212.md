# Exact multiplier symmetry of Paley power roots

[Riemann's translation gap](https://github.com/eliottcassidy2000/math/commit/0de8cc7fbc1e6a94c7a56ca72abb44a795d9435b) says the Paley flip board on 157 labels has sixth roots but none preserving a nontrivial translation. It can nevertheless keep an affine symmetry group of order **26**, and that is maximal inside the affine group of the physical prime line.

## The criterion

Let p≡5 mod 8 be prime, s=(p−1)/4, and A be either Paley adjacency (residue or nonresidue differences, zero diagonal). Let the root exponent be k=2^a 3^e with nonnegative integers a,e, and D=3^e. For a subgroup M of the residue multipliers, write |M|=2^δ h with h odd and δ=0 or 1. Then

    there is a physical graph root T^k=A commuting with M  iff  D divides s/h.

A physical graph matrix here is binary symmetric with zero diagonal and carries the physical prime-line labels. The maximum residue multiplier order, when roots exist, is 2s/D. In particular for p=157,k=6 the available multiplier orders are 1,2,13,26; order three and every larger multiplier subgroup are impossible. No nonresidue multiplier can preserve a root because it exchanges the Paley targets. In the 157 case no nonidentity translation can preserve a root by Riemann's criterion. Every subgroup of the affine group avoiding translations injects into the cyclic multiplier quotient, hence is cyclic; a generator with multiplier not one has a unique fixed point, so the subgroup is conjugate by translation to a multiplier subgroup. This proves the affine maximum there, **not** a maximum among arbitrary vertex permutations.

## Proof

As in the translation result, A kills constants and has minimal polynomial z²+z+1 on the even-weight space W. A physical root commutes with A, and it kills the all-ones vector since its zero diagonal forces 1·T1=0. On W, identify A with multiplication by λ, a primitive cube root in K=F₄, and write β for the K-valued alternating symplectic form whose trace gives the binary dot product. A graph root is exactly a K-linear alternating self-adjoint root on W, extended by zero on constants.

Write H for the subgroup of odd order h. On W viewed over F₂ its permutation module consists of (p−1)/h copies of the regular module: the fixed zero coordinate can be deleted and recovered by even weight. After extending to an algebraic closure, the two A-eigenspaces have equal multiplicity for each H-character, since every nonsquare multiplier sends A to A+I on W and commutes with H. Consequently over K the module is K[H]^(2s/h); its fixed space has K-dimension 2s/h and is nondegenerate (the average over H is a self-adjoint projection). A commuting root restricts there. The eigenvalues of any k-th root of λ have order 3^(e+1), lie in one K-Frobenius orbit of degree D, and alternating self-adjointness gives even dimension over that residue field. The degree follows from v₃(4^b−1)=1+v₃(b); the evenness follows from the nondegenerate alternating field-trace form on the root eigenvalue primary. Thus D|s/h is necessary.

For sufficiency take L=F_(4^D) and a scalar μ∈L with μ^k=λ. It suffices to build the given representation with its form as a field-trace descent from L; then multiplication by μ is alternating and commutes with M.

*Odd M.* Use over L the regular H-module repeated 2s/(hD) times, grouping the copies in hyperbolic pairs of dual regular modules. Trace the alternating form down to K. This has K[H]-multiplicities 2s/h and is isometric to actual W by the following elementary primary description. The trivial block is symplectic. Distinct reciprocal irreducibles give two totally isotropic blocks in perfect duality. A nontrivial self-reciprocal irreducible gives a Hermitian form over its residue field with involution induced by inversion; its trace transfers it to β. Each of these forms is unique at fixed multiplicity. This is the semisimple primary reduction in [Wall's conjugacy paper, §§2.4–2.6](https://doi.org/10.1017/S1446788700027622).

*Even M.* The extra generator is the involution J:v_i↦v_(−i); let N=I+J, and write R=K[x]/x², x=N. Its rank on W is half the dimension, since J has (p−1)/2 physical two-cycles and fixes 0. Its rank on each H-primary is likewise half: N²=0 gives an upper bound of half on each summand, and the total attains the sum. Thus the R[H]-module is free of rank s/h. The balanced symmetric R-form

    β_R(v,w)=β(v,Nw)+x β(v,w)

is perfect, and its x-coefficient recovers β. Perfectness follows either from the top coefficient trace construction or by reducing to the perfect quotient form on W/NW. The diagonal β_R(v,v) lies in K. Moreover the fixed H-block's reduction is nonalternating: on the binary space the dot calculation is v·Nv=v_0², so β(v,Nv) is not identically zero. Its square root is a K-linear H-invariant functional and hence vanishes on (H−I)W. Nonalternation therefore survives on the fixed block.

On that fixed block, a basis making the reduction the identity exists by the classification of nonalternating symmetric forms over a perfect even field. An arbitrary lift has Gram I+xC with C symmetric and zero diagonal (there is no x-term in a diagonal value); a change I+xX with X+Xᵀ=C removes the correction. On distinct reciprocal blocks the perfect pairing again has a dual basis. On a nontrivial self-reciprocal block, use the unique residual Hermitian form; over its coefficient ring E[x]/x², make the reduction I and lift, then solve X+X*=C by taking one triangle freely and solving z+bar(z)=c on each diagonal. The finite-field involution trace is surjective, so every correction is removed. These primary descriptions prove uniqueness here; no general unipotent conjugacy classification is needed.

Now over L[x]/x² use the regular H-module repeated s/(hD) times, with constant standard dot Gram and H permuting its basis labels, and J=I+x. Taking the x-coefficient gives an alternating symplectic L-form. Taking the field trace to K gives exactly the described R[H] type: the regular multiplicities are correct, all diagonals have zero x-coefficient, and the fixed block reduction remains nonalternating (a fixed regular sum has odd length h, and the field trace of squares is not identically zero). Conjugate this model to W. Multiplication by μ is alternating for the top-coefficient form, since the entries of its constant Gram contribute only squares on the diagonal, with no x-term. It commutes with H and J, and its k-th power is λ. This finishes sufficiency and constructs a labeled binary adjacency by trace and transport.

## Dictionary, archive, and replay

The coordinate group is the affine symmetry of a prime-labeled flip board. Translation equivariance constrains the fields available inside the rotation ring; multiplier equivariance instead restricts the dimensions of the multiplicity spaces. Inversion imposes a nonalternating quotient form over the dual-number ring, but this form does not impose another factor of two or three in the budget. These are literal finite module statements, not claims about unlabeled A000568 automorphism maxima, a global Frobenius descent or an absolute shtuka.

The [archived thirteen-ratio peel](https://github.com/eliottcassidy2000/math/commit/8ad034df1d57e0e985064f9f6518c8b0cd2ab8dc) replaces a full clock sweep by exactly the width needed to escape a danger interval. The useful analogy is to retain the largest legal part of a constrained symmetry group rather than give up the group entirely; its lonely-runner estimate does not imply this theorem. Wall supplies the reciprocal-block form description, while the dual-number correction and the fixed-block obstruction above address the physical even subgroup. The next independent test is the full automorphism maximum outside the affine group.

This JS checks the physical Paley identity, the semilinear nonsquare multiplier, and the literal dimensions and inversion ranks for each odd fixed multiplier space at eight primes. It is a check of the physical inputs to the theorem, not enumeration of all roots. In particular p=157,h=13 gives binary fixed dimension 12 and inversion rank 6, while h=3 gives 52 and 26.

```js
function rank(list){
 const basis=new Map();for(let x of list){while(x){const j=x.toString(2).length;if(basis.has(j))x^=basis.get(j);else {basis.set(j,x);break}}}
 return basis.size
}
function replay(p){
 const mod=x=>(x%p+p)%p,b=i=>1n<<BigInt(i),full=b(p)-1n;
 const res=new Set(Array.from({length:p-1},(_,i)=>mod((i+1)**2)));
 const order=(g)=>{let x=g,j=1;while(x!==1){x=x*g%p;j++}return j};
 const A=Array.from({length:p},(_,i)=>[...res].reduce((z,j)=>z|b(mod(i+j)),0n));
 const apply=(col,x)=>col.reduce((z,c,i)=>((x>>BigInt(i))&1n)?z^c:z,0n);
 const mv=(x,g)=>Array.from({length:p},(_,i)=>i).reduce((z,i)=>((x>>BigInt(i))&1n)?z|b(mod(g*i)):z,0n);
 const W=Array.from({length:p-1},(_,i)=>1n|b(i+1));
 const n=x=>x^mv(x,p-1);
 for(let j=0;j<p;j++)if(apply(A,A[j])!==(A[j]^b(j)^full))throw Error("Paley identity");
 const s=(p-1)/4, summary=[];
 const g=[...res].find(x=>order(x)===2*s);
 for(let h=1;h<=s;h+=2)if(s%h===0){
   let z=1;for(let j=0;j<(2*s)/h;j++)z=z*g%p;
   function avg(x){let y=0n;for(let j=0;j<h;j++){y^=x;x=mv(x,z)}return y}
   const V=W.map(avg);if(rank(V)!==(p-1)/h||rank(V.map(n))!==(p-1)/(2*h))throw Error("block rank");
   if(!V.some(v=>(v&1n)!==0n))throw Error("missing nonalternating fixed block");
   for(const v of W)if(apply(A,mv(v,z))!==mv(apply(A,v),z))throw Error("multiplier");
   summary.push([h,rank(V),rank(V.map(n))]);
 }
 const nons=Array.from({length:p-1},(_,i)=>i+1).find(i=>!res.has(i));
 for(const v of W)if(apply(A,mv(v,nons))!==mv(apply(A,v)^v,nons))throw Error("semilinear involution");
 return {p,order2:order(2),sizes:summary,allowed:summary.filter(([h])=>s/h%3===0).flatMap(([h])=>[h,2*h]).sort((a,b)=>a-b)};
}
console.log([5,13,37,61,109,157,181,229].map(replay));
```
