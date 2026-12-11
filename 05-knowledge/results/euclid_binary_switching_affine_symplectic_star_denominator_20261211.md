# Binary switching stars: every permutation can be lifted, but the group can force a large denominator

December 11, 2026. The [cyclic odd-prime obstruction](https://github.com/eliottcassidy2000/math/blob/bea165cce951f3b0ec0bc24074d880549149ae3b/05-knowledge/results/euclid_unmarked_gain_deletion_prime_obstruction_and_ternary_replay_20261211.md) has a different binary counterpart. In one binary switching class, every individual automorphism has a fixed marked-star extension. Nevertheless an entire automorphism group can force a power-of-two denominator that no single-element test detects.

## Every individual binary label permutation has a fixed star

Represent a binary switching class by a symmetric zero-diagonal gain matrix A over F₂. If the label permutation σ fixes its switching class, write
       
    A_(σi,σj) = A_ij + g_i + g_j.
       
To find a switching equivalent representative fixed by σ solve
       
    h_(σi) − h_i = g_i + c
       
for one constant c∈F₂. The only conditions are that each cycle's g-sum equals c times its length mod 2. On an even cycle, take the pair of antipodal vertices and apply the half-cycle. Their gains are exchanged without sign and the change is the full cycle's g-sum, so it vanishes. On two odd cycles compare one vertex from each after the odd common multiple of their cycle lengths. Both labels return, forcing the two odd-cycle sums equal. This supplies c, and h can be constructed around each cycle. The result says `for each σ, some representative`, not `one representative for all σ`.

## An exact collective obstruction on 4^n old vertices

Let V=F₂^(2n) with nondegenerate alternating form B and n≥1. The switching class represented by A_xy=B(x,y) is fixed by G=V⋊Sp(V,B), since translating adds B(a,x)+B(a,y). A marked star extension is identified, by zeroing its star, with one old representative A^g_xy=B(x,y)+g(x)+g(y), g up to constant.

**The exact gcd of the G-orbit sizes of marked star extensions is 2^(n−1).** Equivalently that is the smallest positive deletion augmentation of an invariant signed integer combination. This includes a factor two on 16 old vertices and arbitrary powers of two on larger examples.

To prove the lower bound, set
       
    Q={a∈V : g(x+a)+g(x)+B(a,x) is constant in x}.
       
This is the translation stabilizer, a subspace of codimension c. The function r_g(a)=g(a)+g(0) on Q is a quadratic refinement of B|Q. An affine relabel x↦Lx+b acts by replacing g(x) with g(Lx+b)+B(b,Lx), up to constant. If it fixes the representative, L preserves Q and r_g: on a∈Q the two cross terms B(b,La) and B(La,b) cancel.

Thus the size of this representative's G-orbit is divisible by 2^c times the orbit of r_g under the symplectic stabilizer of Q. Write R=rad(B|Q), dim R=r≤c, and choose a nondegenerate complement W in Q of dimension 2m=2n−c−r, so m≥n−c. The stabilizer induces every bilinear isometry of Q: a symplectic basis for W and a basis of R extend to an ambient symplectic basis by pairing each radical basis vector with an external dual. Hence it induces all combinations of Sp(W), GL(R), and maps adding any linear R-valued function on W. If r_g|R=0, its orbit is one of the two refinement orbits on W, of sizes 2^(m−1)(2^m±1) for m≥1. If r_g|R≠0, the GL action moves through all nonzero linear forms on R, and the shears add arbitrary linear forms on W, giving size (2^r−1)2^(2m). In either case for m≥1 the index contributes at least m−1 binary digits. If m=0, c≥n already. The entire orbit is therefore divisible by 2^(n−1).

For completeness, refinement orbits on a nondegenerate symplectic space are distinguished by the usual two signs. Except for the anisotropic plane, one can find a nonzero zero of the quadratic form: if every nonzero vector had value one, two orthogonal independent vectors in dimension at least four would give a zero on their sum. Pair that zero with a vector of pairing one and, if needed, add the zero vector of the pair to make the second value vanish. Split off the resulting hyperbolic plane and continue. This gives the two normal forms, counted by the sign of the product of the two-coordinate character sums; each pair of binary linear coefficients contributes three positive signs and one negative. This yields the displayed sizes.

Sharpness holds already among representatives **fixed by every translation**, namely the quadratic refinements of B on the whole V. Their two G-orbits have sizes 2^(n−1)(2^n−1) and 2^(n−1)(2^n+1), whose gcd is exactly 2^(n−1). Signed Bézout weights attain it. This argument is about natural marked insertion, not torsion in the unmarked deletion Smith map.

## The smallest orbit is exactly the smaller refinement orbit

The smallest star orbit has size (2^{n-1}(2^n-1)), attained only by translation-invariant refinements of the smaller Arf class. If Q is zero then the translation orbit alone has size (2^{2n}). If Q is nonzero and proper with nonzero radical, of dimension r, its symplectic orbit maps onto the isotropic r-subspaces. Their number is at least (2^{2n}-1): count incidences with lines, using that each line extends to at least (prod_{i=1}^{r-1}(2^i+1)ge 2^r-1) such subspaces by fixing a symplectic quotient of rank (2(r-1)) and taking its Lagrangians. If Q is nondegenerate of dimension 2s strictly between 0 and 2n, its orbit size is (2^{2s(n-s)}{n\brack s}_4ge 2^{4s(n-s)}ge 2^{2n}), by the symplectic order formula and the Gaussian product. Thus every nontranslation-invariant orbit is strictly larger than the smaller refinement orbit (n=1 included). This distinguishes the minimal orbit size from the signed augmentation gcd.

## Replay

```js
const replay=()=>{
const gcd=(a,b)=>b?gcd(b,a%b):a;
const out=[];
for(const n of [1,2]){
 const m=1<<(2*n), h=(1<<n)-1;
 const bit=x=>{let v=0;while(x){v^=1;x&=x-1;}return v;};
 const B=(x,y)=>bit((((x&h)&(y>>n))^((y&h)&(x>>n))));
 const affine=[];for(let s=0;s<2*n;s++)affine.push([1<<s,Array.from({length:m},(_,x)=>x)]);
 for(let a=1;a<m;a++)affine.push([0,Array.from({length:m},(_,x)=>x^(B(x,a)?a:0))]);
 const N=1<<(m-1),tag=new Int32Array(N).fill(-1),orbits=[];
 for(let x=0;x<N;x++)if(tag[x]<0){
  const id=orbits.length,q=[x];tag[x]=id;
  for(let j=0;j<q.length;j++)for(const [b,L] of affine){
   const z=q[j]<<1;let y=0,c=z>>b&1;
   for(let t=1;t<m;t++)y|=(((z>>(L[t]^b))&1)^B(b,L[t])^c)<<(t-1);
   if(tag[y]<0){tag[y]=id;q.push(y);}
  }
  orbits.push(q.length);
 }
 const d=orbits.reduce(gcd);if(d!==1<<(n-1))throw Error(n);
 out.push({n,total:orbits.reduce((x,y)=>x+y,0),gcd:d,orbits:orbits.sort((a,b)=>a-b)});
}
return out;
};
console.log(replay()); // n=1,2; all 32768 representatives at n=2, gcd 2
```
