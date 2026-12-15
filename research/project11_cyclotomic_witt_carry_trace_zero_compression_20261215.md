# A cyclotomic Witt carry has an all-depth trace-zero register

This extends the [pentagonal Fibonacci-quotient specialization](https://github.com/eliottcassidy2000/math/blob/614f62cc312ae8c0c258292e6e9f8c839e81af98/research/project11_pentagonal_witt_carry_is_fibonacci_quotient.md) and the [named split-head row at degree p](https://github.com/eliottcassidy2000/math/blob/bf17db1ebf1ad39dded437aa068704c39a3ce57c/research/project11_witt_degree_p_shear_carry_obstruction.md). It gives an exact smaller register at a cyclotomic ratio of the two split heads, not a compression of arbitrary independent derivative variables or a common pivot in the capped product space.

## The register and its inverse

Let d>1 be odd, p an odd prime not dividing d, R=Z_p[Z]/(Φ_d(Z)) the full completed cyclotomic ring, and z the class of Z (primitive on each component). Let σ(z)=z^p, let ι(z)=z^−1, and use R⁺=R^ι. In this unramified realization z is Teichmüller. Put u=1+z and ω=[bar u], the Teichmüller lift of its residue. Here is a single logarithmic register:

    L = (1/p) log(u^p / σ(u)).

It lies in the **trace-zero submodule of R⁺**, at full p-adic precision. Knowing the residue bar u and L recovers u and hence every Witt digit of [1]+[z]. Specifically put v=(1/p)log(u/ω); then

    L = (p−σ)v,
    v = −Σ_(j≥0) p^j σ^(−j−1)(L),
    u = ω exp(pv).

These series converge for odd p. The inverse does not divide by any nonunit after L has been formed: p−σ is a unit endomorphism with the given inverse, and truncated inversion modulo p^n needs only n summands. For a split pair [a]+[az] with a a known unit, multiply the recovered sum by [a]. This does not remove the need to name a or z.

**Why the trace vanishes.** The cyclotomic norm of 1+z is Φ_d(−1)=1 for odd d>1. This follows inductively by evaluating X^d−1 at −1 (and Φ_1(−1)=−2). Norms commute with Teichmüller lifts, so u/ω has full norm one. Moreover ιu=z^−1u and ιω=z^−1ω, hence u/ω is real. Its norm from R⁺ squares to one and is 1 mod p, so for odd p that norm is one. Apply the logarithm to the product of its conjugates: v has trace zero in R⁺. The same is true of L because σ preserves trace. The operator (p−σ) commutes with ι and the trace, so inversion takes place in that exact submodule.

At first precision this agrees, up to the named unit and sign, with the divided carry: L mod p is the reduction of ((1+z)^p−1−z^p)/(p(1+z^p)). The first positive Witt coordinate of the sum is −σ(bar u) times that reduction. The initial nonzero positive digit is governed by the p-adic order of u−ω, which equals 1+v_p(L) when L is nonzero: logarithm preserves the positive-order valuation and p−σ is invertible at the residue level. For a product statement apply the same argument componentwise, allowing Frobenius to act within each unramified factor. Zero L on a primitive component means u is a root of unity there. For a primitive d-th root with d>3 that is impossible: the algebraic identity would hold in every complex embedding, but at z=exp(2πi/d) one has |1+z|=2cos(π/d)>1. Thus a component cannot lose *every* positive digit except at d=3, though at a particular prime the first digit can vanish.

## Exact rank and the heptagonal register

The finite étale real ring has rank φ(d)/2 over Z_p. Its trace is onto: on an unramified component it reduces to the nonzero trace of a finite separable field extension, and one unit trace value suffices. Thus the trace-zero submodule has rank φ(d)/2−1, even if p divides φ(d)/2. For the entire odd board of size N, with z=1 omitted and p not dividing N, decompose into primitive conductors d>1 dividing N. The register has one trace loss **per conductor**, with total rank

    Σ_(d|N,d>1) (φ(d)/2−1) = (N−1)/2 − (τ(N)−1).

This is a rank of the containing register, not a statement that values from the single fixed cyclotomic unit span it across varying primes. It distinguishes board size 9 (ranks 0 and 2 for conductors 3 and 9) from a single primitive component.

For d=7, put s=z+z^−1. It satisfies s³+s²−2s−1=0, and (1,s,s²) is a Z_p basis of the real ring at p≠7 (the cubic basis discriminant is 49). Trace on the basis is (3,−1,5). Consequently one integral basis of the kernel, working even at p=3, is

    1+3s,       5s+s².

There are two marked coordinates for the **whole** normalized carry, not one Fibonacci quotient and not six unconstrained slots. For conductor 3 the register is zero; for conductor 5 it has rank one, consistent with the pentagonal formula. At p=5 the two heptagonal coordinates of L mod p are (3,0); at p=11 they are (9,4) in this stated basis. The basis is integral and shared, but the values still depend on p.

The [old heptagonal frieze chart](https://github.com/eliottcassidy2000/math/blob/f797a36e6db720826e2ab044e085c941142d0d42/05-knowledge/results/signed_frieze_cut_necklaces_20261206/README.md) marks the cyclotomic choice before passing to a necklace, and is a useful independent example of why a single real trace does not recover an arbitrary cut. Here trace zero is a constraint on a **known** cyclotomic unit, not a projection expected to preserve general Witt products. Compare the [marked trace retraction](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/witt-trace-retraction-deck-and-marked-products.md) and [all-depth split carry docket](https://github.com/eliottcassidy2000/each-problem/blob/main/absolute-shtuka/witt-split-carry-all-depth-threshold.md): the missing source step is an independent positive-derivative input, not a further normalization on this root-ratio test. No ordinary prime return board or full capped membership is asserted at the ramified primes p|N.

## A zero first split derivative does not mean a zero carry

Hold S=a+b fixed in the divided carry C=(a^p+b^p−S^p)/p and vary a with b=S−a. The ordinary first derivative before reduction is a^(p−1)−b^(p−1). At b=za for a unit this is a unit times 1−z^(p−1). It is a unit on every primitive conductor-d component if p is not 1 modulo d, and identically zero otherwise. In the latter case the second derivative is −a^(p−2)(1+z^−1) modulo p, a unit for odd d. The first split-sensitive Hasse coefficient is then the second, not the first. This is a statement about the *transverse derivative* to a fixed combined head, distinct from the value of C: at p=29,d=7 the first derivative is zero, but the carry has the nonzero register (20,24) mod 29.

For the [first digit-two echo](https://github.com/eliottcassidy2000/math/blob/57fa681c1894ca9ea5dcd8677f81ac1cf5c66eb7/research/project11_head_split_witt_carry_summary_and_linear_propagation.md), the trace-zero condition applies to the carry after removing the known cyclotomic unit, not automatically to its product with a common linear digit's (p−1)st power. Division by that linear power is only a valid decoding step when its read is a unit, or when its zero components are separately accounted for.

## Exact finite check

The replay checks 1,156 pairs of prime conductor N and p≥5 below 1000 to precision p³. It computes the divided logarithm from the defining quotient in the cyclotomic ring, tests inversion invariance and full trace (twice real trace), and verifies the stated two-coordinate basis at N=7. Standard unramified Witt identification is also described in [Hesselholt's lectures](https://math.mit.edu/~larsh/papers/s03/wittsurvey.pdf).

~~~js
const prime = n => n>1 && Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).every(d=>n%d!==0);
function packet(N,p){
 const P=BigInt(p), m4=P**4n, m3=P**3n;
 const wrap=(n,m)=>((n%m)+m)%m;
 const zero=()=>Array(N).fill(0n);
 const term=(j,a=1n)=>{const v=zero();v[j%N]=a;return v;};
 const red=(v,m)=>v.map(x=>wrap(x-v[N-1],m));
 const add=(a,b,m)=>red(a.map((v,i)=>v+b[i]),m);
 const scale=(a,k,m)=>red(a.map(v=>v*k),m);
 const mult=(a,b,m)=>{const v=zero();for(let i=0;i<N;i++)for(let j=0;j<N;j++)v[(i+j)%N]+=a[i]*b[j];return red(v,m);};
 const aut=(a,k,m)=>{const v=zero();for(let i=0;i<N;i++)v[i*k%N]+=a[i];return red(v,m);};
 function pow(a,k,m){let b=term(0);while(k){if(k%2)b=mult(b,a,m);a=mult(a,a,m);k=Math.floor(k/2);}return b;}
 function inverseSmall(a,m){for(let k=0n;k<a;k++)if((1n+k*m)%a===0n)return (1n+k*m)/a;throw Error('not a unit');}
 const U=add(term(0),term(1),m4);
 let inverse=zero();
 for(let j=0;j<N;j++)inverse[(j*p)%N]+=(j%2?-1n:1n)*inverseSmall(2n,m4);
 inverse=red(inverse,m4);
 if(mult(inverse,aut(U,p,m4),m4).some((x,j)=>x!==term(0)[j]))throw Error('unit');
 const V=mult(pow(U,p,m4),inverse,m4);
 const W=add(V,term(0,-1n),m4);
 if(W.some(x=>x%P))throw Error('Frobenius');
 const T=W.map(x=>x/P);
 let L=add(T,scale(mult(T,T,m3),-P*inverseSmall(2n,m3),m3),m3);
 // log(1+pT)/p has no terms of n>=4 modulo p^3 for p>=5.
 L=add(L,scale(mult(mult(T,T,m3),T,m3),P**2n*inverseSmall(3n,m3),m3),m3);
 if(aut(L,N-1,m3).some((x,i)=>x!==L[i]))throw Error('not real');
 let tr=zero();for(let j=1;j<N;j++)tr=add(tr,aut(L,j,m3),m3);
 if(tr.some(Boolean))throw Error('trace'); // N prime, full trace = 2 * real trace.
 if(N===7){
   const s=add(term(1),term(6),m3), b1=add(term(0),scale(s,3n,m3),m3);
   const b2=add(scale(s,5n,m3),mult(s,s,m3),m3);
   const c2=wrap(L[2]-L[3],m3), c1=wrap(L[0]-L[3]-2n*c2,m3);
   if(add(scale(b1,c1,m3),scale(b2,c2,m3),m3).some((x,i)=>x!==L[i]))throw Error('two marks');
   return [Number(c1%P),Number(c2%P)];
 }
 return null;
}
let tested=0,examples=[];
for(const N of [3,5,7,11,13,17,19])for(let p=5;p<1000;p+=2)if(p!==N&&prime(p)){
 const r=packet(N,p);tested++;
 if(N===7&&(examples.length<8||r[0]===0||r[1]===0))examples.push([p,...r]);
}
console.log({tested,examples});
~~~
