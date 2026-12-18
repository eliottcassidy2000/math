# Exactly which mass ratios hide a pole on a period-three clock?

The [corrected off-grid example](https://github.com/eliottcassidy2000/math/blob/2906e640d8c6f25100366df945973a364c372d2a/research/tournament-clock-periodic-dark-poles-repeated-off-grid-phase.md) and [mixed-phase compression](https://github.com/eliottcassidy2000/math/blob/9de3b6140f518487c68d767a2fe9624830e5c0f1/research/cauchy-tournament-clock-mixed-phase-dark-pole-compression.md) test a fixed mass profile. Here fix the marks and solve for *every positive mass profile* in one period-three family. The three marked phases all occur.

Take the normalized equation x_(j+1) = ((d−λ m_j)/τ)x_j − x_(j−1), with d≥2τ>0 and strictly positive masses m_j repeating with phases (m_0,m_1,m_2). Starting at site 0, concatenate one or more motifs with three successive Dirichlet lengths

    (2, 2, 2+3h_i),   h_i≥0.

Mark every internal joint; the final joint is the right Dirichlet endpoint. The total length of each motif is a multiple of three, so the phases of its three left endpoints are always 0,2,1. By the [common Dirichlet block theorem](https://github.com/eliottcassidy2000/math/blob/8eb8de9606eb33e3172320234d6baddcfa6c717c/research/tournament-clock-universal-dark-poles-common-block-spectrum.md), a pole is hidden exactly when it is an eigenvalue of every block.

**Classification.** Put g=gcd_i(h_i+2). No dark pole exists unless m_0=m_1=a. For this equality, precisely g−1 positive ratios m_2/a are allowed:

    m_2/a = 1 − (2τ/d) cos(π k/g),    k=1,…,g−1.

For each allowed ratio the unique hidden eigenvalue is λ=d/a. If some h_i is odd, the physical gcd of all marks and the interval length is one, but the entire nonuniform list persists when g>1. Ratios come in complementary pairs about 1. At d=2τ the first mixed skeleton (2,2,5) admits exactly 1/2 and 3/2, not just one tuned example. Combining (2,2,5) and (2,2,8) removes both poles for **every** positive mass profile (gcd(3,4)=1). All admissible ratios are positive, since d≥2τ and the cosine is strictly less than one.

## Proof

The first two blocks in each motif have one internal site of phases 1 and 0 respectively. Their eigenvalues are d/m_1 and d/m_0, which must agree. Write c=(d−λm_2)/τ. At λ=d/a the phase sequence of the recurrence coefficients is (0,0,c). The third block starts in phase 1. For its length 2+3h write F_h for its right Dirichlet value with normalized left data (x_0,x_1)=(0,1) relative to that block. At h=0 its sole interior coefficient is c, so F_0=c. At h=1 the four interior coefficients are c,0,0,c; expanding the continuant gives F_1=1−c². The period transfer has determinant 1 and trace −c (multiply the three one-step matrices). Thus Cayley–Hamilton gives F_(h+2)=−cF_(h+1)−F_h. It follows from these two initial values that

    F_h = (−1)^h U_(h+1)(c/2),

where U is the Chebyshev polynomial of the second kind. All zeros have c=2 cos(π k/(h+2)), 0<k<h+2. The cosine is injective on (0,π); simultaneous zeros are exactly the reduced angles whose denominators divide every h_i+2. This yields g−1 ratios and proves necessity and sufficiency. If any h_i is odd, some joint or the right endpoint has odd position, whereas the bank contains position 2; their physical gcd is one. Repeating a motif does not impose any new constraint on the ratio, but adding even one coprime denominator destroys the hidden pole.

This is an inverse-design classification for one family of spectral paths. Neither the slot masses nor the finite monodromy are a construction of absolute shtuka data.

## Numerical cross-check of the exact proof

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function close(c,blocks){const u=[0,0,c];let j=0,a=0,b=1,error=0;
 for(const h of blocks)for(const len of [2,2,2+3*h]){
  for(let k=0;k<len;k++){j++;[a,b]=[b,u[j%3]*b-a];}
  error=Math.max(error,Math.abs(a));
 }
 return error;
}
for(let h=0;h<=12;h++)for(let k=0;k<=12;k++){
 const blocks=[h,k],g=gcd(h+2,k+2);
 for(let z=1;z<h+2;z++){
  const c=2*Math.cos(Math.PI*z/(h+2));const want=(z*(k+2))%(h+2)===0;
  if((close(c,blocks)<1e-7)!==want)throw Error('cosine '+[h,k,z,g]);
 }
}
if(close(1,[1])>1e-12||close(-1,[1])>1e-12||close(1,[1,2])<0.1||close(0,[0])>1e-12)throw Error('fixtures');

```
