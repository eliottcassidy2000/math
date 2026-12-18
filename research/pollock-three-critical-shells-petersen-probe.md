# Pollock's virtual offset chart has three critical shells, not just the Petersen shell

The [marked Petersen local calculation](https://github.com/eliottcassidy2000/math/blob/05d03d909b4dfc75c271d3d8a716c8f0c8274494/05-knowledge/results/gauss_pollock_virtual_segre_local_density_marked_petersen_20261211.md) computes the zero fiber exactly. Keep the same fixed-sum chart
```
r₁+⋯+r₅=−1,       G(r)=(1+Σ rᵢ³)/3.
```
At every prime p≥7 there are **three** critical fibers with respectively 10, 5, and 1 nodes. All other fibers have only smooth points. Every target residue of this chart has smooth solutions at all powers of p, with an explicit uniform lower bound. That is stronger than repairing the zero chart, but remains a local theorem, not a proof of five positive tetrahedra.

## 1. The marked counts 10, 5, 1

Eliminate r₅. The four derivatives are rᵢ²−r₅², so a critical point has rᵢ=aεᵢ with εᵢ in {±1}. Choose the overall sign so d=Σ εᵢ is positive; d=1,3,5 and a=−1/d. The respective targets are 0, 8/27, 8/25, distinct modulo every p≥7. There are 10,5,1 configurations: the minus-sign sets are pairs, singletons, and the empty set. The pairs are the actual Petersen vertex labels (adjacency by disjointness); the two other counts come from changing the sign multiplicity, not from reusing the same Petersen graph on every fiber.

For a perturbation h with sum zero, the exact quadratic term at a critical point is Q=Σ rᵢ hᵢ². After eliminating h₅ its determinant is (∏rᵢ)(Σ1/rᵢ)=a⁴d∏εᵢ, by the rank-one determinant identity. The three determinant square classes are 1, −3, and 5. Consequently the Petersen shell is always split, but the two new shells have split or nonsplit quadratic models depending on the prime.

## 2. Exact finite field count in O(p)

Write A(s)=s(s+2)²+4λ and B(s)=s(5s²+16s+16)+16λ, where λ is the target. With χ the quadratic character, χ(0)=0, put
```
U=Σ_(s in F_p) χ(s A(s)),     V=Σ_(s in F_p) χ(A(s)B(s)).
N_p(λ)=p³−2p+3pU+pV+2p²·1_(λ=0).
```
To check this, pair the first four coordinates into sums s,t and differences u,v, and put S=s+t. The equation is s u²+t v²=S[(S+2)²+st]+4λ. For unit s,t, the number of (u,v) is p−χ(−st) off the zero right side, and p+(p−1)χ(−st) on it. The total of χ(−st) over unit pairs vanishes. For S≠0 the zero right side forces st=−A(S)/S and the pair multiplicity then is 1+χ(B(S)/S) when st is nonzero. The weighted correction from these S is p(U+V−1_(λ≠0)); the S=0 unit-pair correction is p(p−1) when λ=0 and zero otherwise. One vanishing coefficient contributes p(p−1+U), twice; both vanishing coefficients contribute p² only when λ=0. Summing gives the formula.

At λ=8/27 the two cubics factor as
```
A(s)=(s+2/3)²(s+8/3),      B(s)=5(s+4/3)²(s+8/15).
```
Summing the resulting quadratic characters (and removing the roots discarded by square cancellation) gives U=−1−χ(−3) and V=−χ(5)−2χ(−3). Thus the five-node shell has the closed count
```
N_p(8/27)=p³−5p−5pχ(−3)−pχ(5).
```
At λ=8/25 it is B that factors as 5(s+4/5)²(s+8/5), reducing the other sum to a quartic character sum with one deleted point. There is no need to pretend it has the same count as the zero shell.

## 3. Uniform lifts and an exact recursive density

For a target t modulo p^k with k≥2, take m=10,5,1 or 0 according to the critical fiber t mod p, and let τ be the corresponding critical value when m>0. Smooth residues contribute (N_p(t mod p)−m)p^{3(k−1)} solutions. A critical residue contributes zero unless t≡τ mod p²: at h=pz the new quadratic and cubic terms are divisible by p². If that holds, its contribution is p⁴ times the count at precision k−2 for
```
Q(z)+p C(z)=(t−τ)/p²,
```
where C is homogeneous cubic. All nodes in that fiber have the same normalized count. If ε is the character of the determinant square class, write ρ_j(y) for the count of this quadratic-plus-p-divisible-cubic model divided by p^{3j}; put ρ₀=1. The exact rules are:

- Unit y: ρ_j(y)=1−ε/p² for j≥1.
- At j=1 and p|y: ρ₁(y)=1+ε/p−ε/p².
- At j≥2 and p|y: the smooth contribution is 1+ε/p−ε/p²−p⁻³. Add p⁻²ρ_(j−2)(y/p²) only when p²|y.

The next model has its cubic term still more divisible by p. To justify the counts, the four-dimensional nondegenerate form has p³−εp solutions for a nonzero field target and p³+ε(p²−p) for zero (diagonalize and take four quadratic Gauss sums). Its only singular point is the origin, and rescaling there gives the recurrence. For the original cubic this describes the exact local density at *any* p-adic target, not just at zero.

Finally for every field target at least (p−1)(p−4) ordered unit coefficient pairs (s,t) have nonzero right-hand side: the zero condition has at most two ordered choices per S≠0, and at most p−1 extra when S=0. Each remaining pair gives at least p−1 solutions. At most ten total residues are singular in a fiber. Hence every target has at least (p−1)²(p−4)−10 smooth residues, positive already at p=7. Hensel lifting gives a uniform lower bound of [(p−1)²(p−4)−10]/p³ on the normalized solution count at every precision. This removes a proposed *local* obstruction even with fixed offset sum. It does not control whether the same five lifts can be chosen positive and of the required size; that is the global problem.

For the broader program, [Basak–Dong–Saettone–Zaharescu](https://doi.org/10.1093/imrn/rnaf180) prove the icosahedral and dodecahedral versions, while [Brady](https://doi.org/10.1112/jlms/jdv061) proves seven-octa coverage above exp(10⁷). This note concerns the still-open tetrahedral version. It neither uses the unrelated cubic Moore existence problem as an assumption nor claims a finite search at the remaining octahedral scale.

## Exact replay

Check every field target at eight primes by enumerating the four free coordinates, as well as the closed five-node count.

```js
const mod=(x,p)=>(x%p+p)%p;
for(const p of [7,11,13,17,19,23,29,31]){
 const chi=x=>{x=mod(x,p);if(!x)return 0;for(let i=1;i<p;i++)if(mod(i*i,p)===x)return 1;return -1};
 const inv=x=>{for(let i=1;i<p;i++)if(mod(x*i,p)===1)return i;throw Error("inverse")};
 const C=new Int32Array(p),cube=Array.from({length:p},(_,a)=>mod(a**3,p));
 for(let a=0;a<p;a++)for(let b=0;b<p;b++)for(let c=0;c<p;c++)for(let d=0;d<p;d++){
  const e=mod(-1-a-b-c-d,p);C[mod((1+cube[a]+cube[b]+cube[c]+cube[d]+cube[e])*inv3(p),p)]++;
 }
 function inv3(p){return p%3===1?(2*p+1)/3:(p+1)/3;}
 for(let t=0;t<p;t++){let U=0,V=0;for(let s=0;s<p;s++){
   const a=s*(s+2)**2+4*t,b=s*(5*s*s+16*s+16)+16*t;
   U+=chi(a*s);V+=chi(a*b);
  }
  const v=p**3-2*p+3*p*U+p*V+(t===0?2*p*p:0);
  if(v!==C[t])throw Error([p,t,v,C[t]]);
 }
 const t=mod(8*inv(27),p);
 if(C[t]!==p**3-5*p-5*p*chi(-3)-p*chi(5))throw Error("five");
}
```
