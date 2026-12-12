# The Paley card reads the first torsion jump over every even extension

**Result.** For a Jacobian from an even Paley cut over q≡3 mod 4, let h be the number of independent rational level-two classes that halve over the base. Over an extension of degree r with s=v₂(r)≥1, all 2^(s+1)-torsion is rational. Exactly **2h** marked directions lift one step further, to 2^(s+2)-torsion. In particular Hadamard's two six-cards over F₁₉ have respectively two and four such directions over *every even extension*, although their full Frobenius polynomials there coincide. Kaczynski's F₂₃ pair has the same separation, with the stronger equality of the base Frobenius polynomials themselves.

## The first nonautomatic digit

Choose the integral 2-adic Tate lattice and write the base Frobenius F=I+2B, valid since the branch points give full rational J[2]. Put D=B mod 2, the marked operator in [Euler's row-Laplacian rule](https://github.com/eliottcassidy2000/math/commit/45fdc4eb7ad960e6027e60e4821861198e1ff7e1). Then
    F²−I=4B(B+I).
Multiplication by an odd exponent leaves the first nonzero matrix digit unchanged: the geometric sum of an odd number of powers is I mod 2. Squaring a matrix already congruent to I mod 4 multiplies its difference from I by 2 times an integral matrix congruent to I mod 2. Thus for every r as above
    (F^r−I)/2^(s+1) ≡ D(D+I) mod 2.
On 2^(s+2)-torsion, the Frobenius correction of a lift of a marked level-two point is exactly the value of this last operator on that point. So the lift space is
    ker D(D+I) = ker D ⊕ ker(D+I).
The equality follows directly: for v in the product kernel, (D+I)v is in ker D and Dv is in ker(D+I), and their sum is v. The two summands are the base and quadratic-twist halvable spaces on the common level-two marking (twisting replaces F by −F).

The Weil similitude F*F=qI gives, on reducing its divided-by-two identity, D*+D=((q−1)/2)I over F₂. For q≡3 mod 4, D+I is thus the adjoint of D and has equal nullity, giving 2h. For q≡1 mod 4 the direct-sum formula still holds, but the two nullities need not coincide. With no marked data beyond D this theorem prices only the *first* digit beyond automatic rationality, not the full higher torsion.

For [Hadamard's F₁₉ pair](https://github.com/eliottcassidy2000/math/commit/20ef81d16e6613bf85affbebb58c78bcac2acd53) and [Kaczynski's F₂₃ pair](https://github.com/eliottcassidy2000/math/commit/b9ac2cd0fcac4316f0cdb924eca698d6d3639441), the base h values are 1 and 2. At degree two the rational 8-torsion groups are C₈²×C₄² and C₈⁴ in both examples. At any even extension, these two levels shift by s−1. This complements [the mod-8 recovery of the base polynomial](https://github.com/eliottcassidy2000/math/commit/195ad551b55648bfa14625d255f46b3b2760fa16): the polynomial and the marked integral return are different reads.

[Lagrange's concurrent shifted-union theorem](https://github.com/eliottcassidy2000/math/blob/a17084e623c7e9fb4346ed4ee43fd99f4c2b362b/05-knowledge/results/lagrange_paley_even_extension_integral_torsion_tower_20261212.md) gives the full integral Smith list over each even extension when both normalized base and twist lists are supplied. The marked formula above determines its first layer from the card alone.

## When full rational 4-torsion is already present

If F≡I mod 4, every 2-primary Smith exponent of F^r−I equals its base value plus v₂(r). This follows by the same odd geometric sum and successive squaring, now starting at F rather than F², using integral invertible factors. The group is the Tate-lattice cokernel, since rational 2-power torsion is the kernel of F^r−I on the Tate lattice tensored with Q₂/Z₂. See [The Structure of the Group of Rational Points of an Abelian Variety over a Finite Field](https://arxiv.org/abs/2006.00637) for a broader context; the unit factor proof here needs no endomorphism-ring hypotheses. In particular the [F₇₃ Paley quartet collision](https://github.com/eliottcassidy2000/math/commit/d7e1936e57525d38f9e3adcb61f159f6e57b79c9) has exponents (2+s,4+s) versus (3+s,3+s) in degree r. The distinction never disappears.

In contrast full rational 4-torsion eliminates sign ambiguity for the *polynomial*: all the eigenvalues belong to 1+4O in a common 2-adic splitting field. That group is torsion-free (odd powers preserve the first nonzero digit, squaring raises its valuation by exactly one). Therefore any extension polynomial uniquely fixes the base polynomial among these varieties, although it need not give even the base 8-torsion.

## Replay

The code checks 1,048,576 entry identities for the first digits of F² and F⁴ over all four-by-four binary seeds, the coprime-kernel identity for the same seeds, and reconstructs the operator from the four literal Paley cards.

```js
const rk=M=>{M=M.map(r=>r.slice());let k=0;for(let j=0;j<M[0].length;j++){const i=M.findIndex((r,i)=>i>=k&&r[j]);if(i<0)continue;[M[k],M[i]]=[M[i],M[k]];for(let l=k+1;l<M.length;l++)if(M[l][j])M[l]=M[l].map((v,h)=>v^M[k][h]);k++;}return k;};
const mm=(A,B,m=2)=>A.map(r=>B[0].map((_,j)=>r.reduce((s,v,k)=>s+v*B[k][j],0)%m));
const plus=(A,c,m=2)=>A.map((r,i)=>r.map((v,j)=>((v+(i===j?c:0))%m+m)%m));
const G=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>Number(i!==j)));
function test(Q,q=19){
 const chi=Array(q).fill(1);chi[0]=0;for(let i=1;i<q;i++)chi[i*i%q]=0;
 const M=Q.map((a,i)=>Q.map((b,j)=>i===j?0:chi[(a-b+q)%q]));
 M.forEach((r,i)=>r[i]=r.reduce((s,x)=>s^x,0));
 const H=G.map((r,i)=>r.map((_,j)=>M[i+1][j+1]^M[i+1][0]^M[0][j+1]^M[0][0]));
 // Row action D, so H=D G and G is its own inverse.
 const D=mm(H,G),C=mm(D,plus(D,1)),Dstar=mm(mm(G,D[0].map((_,j)=>D.map(r=>r[j]))),G);
 if(JSON.stringify(Dstar)!==JSON.stringify(plus(D,1)))throw Error('adjoint');
 return [4-rk(D),4-rk(C)];
}
let checks=0;
for(let s=0;s<65536;s++){
 const D=G.map((r,i)=>r.map((_,j)=>(s>>(4*i+j))&1));
 const F=plus(D.map(r=>r.map(v=>2*v)),1,64),W=mm(F,F,64),Z=mm(W,W,64),C=mm(D,plus(D,1));
 for(let i=0;i<4;i++)for(let j=0;j<4;j++){
  if((W[i][j]-(i===j?1:0))/4%2!==C[i][j] || (Z[i][j]-(i===j?1:0))/8%2!==C[i][j])throw Error('carry');
  checks++;
 }
 if(4-rk(C)!==8-rk(D)-rk(plus(D,1)))throw Error('coprime kernels');
}
console.log(checks,test([0,6,9,14,15,18]),test([0,5,9,14,15,18]),test([0,1,2,3,5,14],23),test([0,1,2,3,5,21],23));
```
