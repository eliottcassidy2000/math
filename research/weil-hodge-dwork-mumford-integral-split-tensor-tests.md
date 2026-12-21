# Two integral gluing tests behind the Dwork and Mumford Hodge constructions

[Zheng's Dwork preprint, Example 1.1 and Proposition 11.2](https://hexagonmath.org/pdf/2612.04681v1) constructs divisorial support for the rank-five primitive exterior square of the rank-four invariant quintic cohomology. The [beyond-CM experiments, Mumford §4 and the marked conductor-seven verification](https://github.com/ContinuumCoder/Experiments-on-the-Hodge-conjecture-beyond-CM) construct two exceptional rational classes on the Mumford fourfold square; their separate standard-factor contractions produce the directions missing from divisor products. These are different geometric constructions. A common integral question is what happens when one first separates rational components and then tries to put them back together. The following are exact **lattice-model extensions**, not new claims about algebraic cycles or the Betti lattices of the cited examples.

## Dwork-type primitive test: the integral polarization type matters

Let U be an alternating lattice of rank 2g, with elementary divisors d₁|⋯|d_g and symplectic blocks p_i,q_i satisfying 〈p_i,q_i〉=d_i. Write c:Λ²U→Z for contraction and P=ker c, and let Ω=Σ_i(d_g/d_i) p_i∧q_i span the primitive integral line of the inverse pairing. This vector is primitive because its last coefficient is 1. It satisfies c(Ω)=g d_g, whereas c(Λ²U)=d₁ Z. Thus
```
(Λ²U)/(P + ZΩ) ≅ Z/(g d_g/d₁).
```
At rank four this is Z/(2d₂/d₁), even when the polarization is not unimodular. In a unimodular rank-four model it is Z/2. The rank-five space supported by Zheng is rational primitive cohomology; the formula gives a different integral audit and requires measuring d₂/d₁ on the **actual** integral invariant lattice before assigning it a numerical defect. It does not calculate the index of the image of Zheng's support correspondence.

## Mumford-type split tensor: the four rational parts hide eight 2s and one 4

Take three rank-two integral symplectic lattices L₁,L₂,L₃, and the split tensor lattice W=L₁⊗L₂⊗L₃. On Λ²W, let τ_i exchange the i-th local tensor factors of the two copies; the product τ₁τ₂τ₃ is −I. Over Q this gives four joint sign spaces, of ranks 1,9,9,9: the all-alternating line and the three choices of a single alternating factor. Let S be the sum of their saturated intersections with Λ²W. Then
```
(Λ²W)/S ≅ (Z/2)^8 ⊕ Z/4.
```
To prove it, index the elementary basis of W by three-bit strings. For an exterior pair e_x∧e_y retain the subset of coordinates where x and y differ and their common bits elsewhere. If the subset has size s, this forms a block of size 2^(s−1). Choose one differing coordinate as a pivot; the other s−1 local swaps generate a transitive regular basis of the block, taking signs from the actual swaps so there is no ambiguity. In that basis the saturated integral eigenlines have precisely the Sylvester Hadamard columns H₂^(⊗(s−1)). Their Smith entries are 2^j of multiplicity binom(s−1,j), by taking the tensor powers of Smith diag(1,2) for H₂. There are twelve size-one blocks, six size-two blocks, and one size-four block. They give 19 unit entries, eight twos, and one four. The same block recipe works with more rank-two split factors.

## The split invariant quotient distinguishes divisor products from their saturation

In the same split model, the product of the three standard SL₂ factors has four inequivalent constituents in Λ²W as above. Identify invariant tensors in Λ²W⊗Λ²W with equivariant endomorphisms using its unimodular induced pairing. Any rational invariant endomorphism is scalar on each constituent. Its integrality on the size-four orbit block says exactly that the four scalar values are the Hadamard transform of four integers: in the regular basis that endomorphism is convolution, with these four integers as its matrix entries. Conversely these integers give an integral operator on *all* blocks, as a linear combination of I,τ₁,τ₂,τ₁τ₂. Thus those four operators are an integral basis of the invariant tensor lattice.

Consider the formal exterior cohomology of two copies of W, taking as divisor generators the two primitive polarization classes and the primitive mixed inverse-pairing class. In the middle Λ²W⊗Λ²W slot, their products generate, up to signs,
```
  2I,             4Π_all− = I−τ₁−τ₂+τ₁τ₂ .
```
The 2 is the two orders of multiplying mixed degree-two terms before collecting into exterior pairs. The 4 is the contraction of the rank-eight polarization bivector with itself in the induced pairing, or follows from the character projector formula. The saturated span adds I. Consequently the quotient by the displayed formal divisor products is Z²⊕Z/2, and the quotient by their saturation is Z², with representatives τ₁,τ₂. It gives an exact split-model explanation of two rational extra directions and an independent integral index-two warning. It is **not** an integral Hodge theorem: the actual corestricted Mumford model need not have this split integral lattice, and the local swap operators need not individually descend in its rational chart.

The [A₂ Prym](https://github.com/eliottcassidy2000/math/blob/9c021c43e88ef7d7a7a15d5a375339ad85e2ea40/research/hadamard-riesel-prym-A2-polarization-and-three-torsion-gluing.md) is the earlier literal example that a rational or unpolarized splitting misses a finite seam; here the two models exhibit 2-primary seams rather than its 3-primary mark. The [equivariant mixed-clock Smith layers](https://github.com/eliottcassidy2000/math/blob/b344c4886a8515ca5e7a2efce974a010ddafe990/research/weil-riesel-mixed-clock-equivariant-smith-layers.md) supply the analogous difference between constituent ranks and an integral sum. The [Paley split quartets](https://github.com/eliottcassidy2000/math/commit/f0c9f7376277260c005ae3917eb062c5eea3ff41) motivate keeping the actual tensor swaps, rather than treating four equal-looking labels as interchangeable. The next concrete geometric inputs are actual lattice Gram matrices and marked cycle or support correspondences; none of these abstract quotients substitutes for those inputs.

```js
const h=x=>{let n=0;while(x){n++;x&=x-1;}return n;};
let pairs=[0,0,0,0],blocks=[0,0,0,0];const k=z=>{let r=[];for(let i=0;i<3;i++)if(z>>i&1)r.push(i);return r;};
for(let x=0;x<8;x++)for(let y=x+1;y<8;y++)pairs[h(x^y)]++;
for(let s=1;s<=3;s++)blocks[s]=pairs[s]/2**(s-1);
const smith=[0,0,0];
for(let s=1;s<=3;s++)for(let a=0;a<1<<(s-1);a++)smith[h(a)]+=blocks[s];
if(pairs.join()!=="0,12,12,4"||blocks.join()!=="0,12,6,1"||smith.join()!=="19,8,1")throw Error({pairs,blocks,smith});
const sign=(j,i)=>h(j&i)%2?-1:1;
for(let i=0;i<4;i++)for(let j=0;j<4;j++){let x=0;for(let k=0;k<4;k++)x+=sign(k,i)*sign(k,j);if(x!==4*(i===j))throw Error("orthogonality");}

```
