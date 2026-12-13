# Which algebraic scalene placements are universal, and what fails at rank two?

The [Baker-based universal placements](https://github.com/eliottcassidy2000/math/commit/e98ce810f08ff29a18b4d7bac3be0c7e05c2c92f) remove the size bound from the [rational inverse](https://github.com/eliottcassidy2000/math/commit/6a261fcb5adab5d9075e0890ce0dd200d6f64716). Here are the converse and the exact non-universal collision classification at rational rank two when the two tilts have irrational ratio. The latter shows when an additional norm read still cannot recover area.

Normalize the half-perimeter to one; write the algebraic wire lengths as a=1−α, b=1−β, c=α+β, with α,β>0 and α+β<1. The full curve identifies the probability law on
```text
X_i=log₂ S+α log₂(j/u_i)+β log₂(j/v_i),
```
with block multiplicities m_i, atom mass P_i=m_i u_i v_i/S, kept area S, and inner width j, as in the cited inverse. These are exact curve laws, not numerical point estimates. Write r_i=j/u_i and t_i=j/v_i.

## Universality is equivalent to rational rank three

For algebraic α,β, equality of any two atom values means that for each prime ℓ the difference of the three rational-coordinate valuations belongs to the rational kernel of (1,α,β). To see this, expand the logarithms in prime logarithms. These are Q-independent by unique factorization, hence independent over the algebraic numbers by [Baker’s linear-independence theorem](https://www.cambridge.org/core/journals/mathematika/article/linear-forms-in-the-logarithms-of-algebraic-numbers-ii/123780AC339E1DAD5460D936F2C863CE). The additional assumption in that theorem about 2πi is automatic for real logarithms. Thus if 1,α,β are Q-linearly independent, the coordinates are separately determined. The masses then give m_i j²=P_i S r_i t_i, leaving only the usual common integer rescaling from a primitive representative. Knowing jS then gives j.

Conversely, rational dependence of 1,α,β is equivalent to rational dependence of a,b,c by the invertible linear change of coefficients. For any nonzero integer relation a g_u+b g_v+c g_j=0, compare one-block masks with widths equal to powers of 2 whose exponent triples differ by (g_u,g_v,g_j). Choose the initial exponents large enough for all widths to be positive integers. Both constant curves have the same atom, and the masks are not related by common rescaling with compensating multiplicity, since each has multiplicity one. This proves necessity for the whole positive integer model, not just necessity for a particular atom decoder.

## Rank two with irrational tilt ratio: exactly one more rational scaling

Let α/β be irrational but let (1,α,β) have rational rank two. Let g=(g_0,g_1,g_2) be a primitive integer kernel generator, so g_0≠0. At fixed S, a given atom uniquely determines its pair (r_i,t_i). Across two realizations of the same law, that atom's exponent differences at each prime are integer multiples of g. The first coordinate is the exponent of S′/S, the same for every atom, so the multiple is independent of the atom. Thus one positive rational d fits the *whole law*:
```text
S′/S=d^g0,       r_i′/r_i=d^g1,       t_i′/t_i=d^g2.
```
With e=j′/j, matching the masses gives the exact remaining conditions
```text
u_i′/u_i=e d^(−g1),  v_i′/v_i=e d^(−g2),
m_i′/m_i=d^(g0+g1+g2)/e².
```
Conversely all these equations preserve both atom locations and masses whenever the new dimensions and multiplicities are positive integers. Consequently an area reading removes the extra ambiguity (sets d=1), but knowing the norm jS alone only sets e=d^(−g0). It does not remove d universally: take d=2, e=2^(−g0) and use large enough powers of 2 for the original widths and multiplicities to make both lists integral. The kept areas necessarily differ because g_0≠0. Similarly fixing j alone imposes e=1, still leaving possible nontrivial d.

For a small exact witness choose α=√2/8, β=1/2−α, so g=(−1,2,2). One 2×2 block with j=1 and two 1×1 blocks with j=2 have identical constant curves equal to 3/2 and the same squared Frobenius norm 4, but their areas are 4 and 2. This is why a norm mark alone is not enough on this rank-two locus.

The rank-two shape classification here assumes α/β irrational. When the tilt ratio is rational the ordered ratios can collide even at fixed area, and rational-direction ghost constructions are a different mechanism. No approximation bound, decoder from noisy samples, or absolute address recovery is asserted.

```js
const assert=(v,m)=>{if(!v)throw Error(m)};
// Base-2 exponents, with each X in the basis (1,sqrt(2)) scaled by 8.
const atom=(s,j,u,v)=>[8*s+4*(j-v),(j-u)-(j-v)];
const x=atom(2,0,1,1), y=atom(1,1,0,0);
assert(x.join()==='12,0'&&x.join()===y.join(),'equal atom');
const areaA=2*2,areaB=2*1*1;
assert(areaA!==areaB&&1*areaA===2*areaB,'equal norm but differing area');
for(let s=-4;s<=4;s++)for(let x=-4;x<=4;x++)for(let y=-4;y<=4;y++){
 assert((8*s+4*y===0&&x-y===0)===(x===y&&y===-2*s),'primitive kernel');
}
console.log({atom:x[0]/8,areas:[areaA,areaB],squaredNorm:1*areaA});
```
