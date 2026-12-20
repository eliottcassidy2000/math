# Fuse the two Chapter 15 ideal cuts to charge reduction precision only once

In the [BSD rank manuscript, Lemmas 15.7–15.9](https://github.com/openai/math/blob/82134501e62799757b9ca899d24403885c3dd1bf/preprints/The-rank-conjecture-of-Birch-and-Swinnerton-Dyer-for-elliptic-curves-over-Q-December-19-2026/build/main.tex#L61300-L61460), the prime-field marker is first obtained from a bracket and two alignment ideals. A common auxiliary form is then compared to a power of that marker after reduction. The literal composite can bypass the intermediate powered marker. This is a reduction of slack in the stated proof method, not an independent proof of the comparison functors or rank equality.

**Result.** Keep the same auxiliary form and finite-prime set as the chapter. For every good q in the set the direct ordinary-model certificate uses blocks of only

    L_q = ceil(b n q / 10)

rather than b n q. It reuses the same bracket/alignment kernels, the same powers of their equations, and the same ≥98% length fraction, conditional on the manuscript's section comparison, exactness and saturation inputs. No change to the coefficient-height budget or its set of primes is required. The leading reciprocal-prime credit per step is ten times the one written in the source. The [separate shorter-block calculation](https://github.com/eliottcassidy2000/math/blob/b4a4ef481f385ae71d0db38716f5e44f5c342b88/research/riemann-bsd-shorten-block-prime-credit.md) retains the intermediate powered marker and obtains seven with explicit room. This paper trail distinguishes fusing two reductions from merely reducing the second block size.

## Exact finite monomial certificate

Use integral local frames near the common special-fiber zero locus, as in Lemma 15.7. The unpowered Frobenius marker satisfies

    Phi_q(P(z)) ∈ J := (q, f, u, v^q),

where f is the bracket and (u),(v) are the two diagonal ideals in those frames. For positive integer A,B,C,D the sharp **universal monomial** threshold for

    J^R ⊆ (q^D, f^A, u^B, v^C)

is

    R_min = (D−1)+(A−1)+(B−1)+floor((C−1)/q)+1.

Indeed an escaping exponent vector is bounded by the four individual upper bounds on the right, and their corner occurs in the formal polynomial model over Z_q. This sharpness is about the monomial implication, not this specific elliptic curve (its equations may yield other relations).

The original auxiliary congruence F∈(q^{r_q},Phi_q^{r_q}) implies F∈(q,Phi_q)^{r_q}; [Shannon's cheaper simplex congruence](https://github.com/eliottcassidy2000/math/blob/bb02162352b758675b06f3401c620f87f5ca02d9/research/shannon-bsd-prime-field-simplex-jet-index-and-auxiliary-height.md) gives the same latter assertion directly. Substitute **before** reducing or testing any powered marker. Raising the auxiliary section to its block exponent L_q K/(2h) gives membership in J^R with R=r_q L_q K/(2h)=L_q K/(2bq). Work along the cofinal integral powers as in the underlying construction; bounded floor changes are absorbed by the strict margin below. Take A=0.03nK, B=e_n K, C=e_(qn)K, D=ceil(rho K) with the integral power conventions of the manuscript. The inequality already used in its proof of (15.8) is

    0.03nK + e_n K + e_(qn)K/q + ceil(rho K) < 0.05nK.

For L_q=ceil(b n q/10) we have R≥0.05nK, so the auxiliary block section itself is in (f^A,u^B,v^C) modulo q^D. There is **only one q^D cutoff**. Using a powered Phi as an intermediate certificate and then spending further q precision to reach it would count the same error direction twice. More precisely any fixed integer L with L/(2bq)>0.03n+e_n+e_(qn)/q+rho works along sufficiently large K.

## What is transferred, and what is not

The membership above is local in integral frames; outside the common zero locus at least one generator is already a unit. For a fixed finite set of q, the block lengths are fixed before taking N large. Use the *same* regular sequence and twisted Koszul argument as Lemma 15.7, now for the line of the whole block. The three divisors subtracted in the Koszul complex have unchanged thicknesses. The block changes only the z-width by its fixed L_q units, and w≥m(N)/2 tends to infinity. Hence all the special-fiber ampleness inequalities remain satisfied after absorbing that fixed width expenditure, and the same induction on the q-adic thickening gives the ordinary global section containment. Its ordinary dual kernel contains the common bracket/alignment kernel. Provided the manuscript's kernel-length transfer (apparent intended reference I.9.7; see the citation audit below), tensor exactness and saturated endpoint embeddings are applied as there, this yields the very same ≥0.98 kernel fraction on the block composite. If one does not reapply that transfer to the block itself, the unconditional conclusion stops at ordinary ideal/section membership; one should then use the already-separated sevenfold certificate rather than asserting tenfold inside the axiomatic model.

As in (15.12), the composite kernel length is at most the sum of lengths of individual kernels when the generic arrows have equal positive rank. For fixed primes, division by the number of shortenings and passage to large width changes the finite-place term from 0.98 rho Σ log(q)/(bnq) to 0.98 rho Σ log(q)/L_q. Since L_q≥bnq/10 and differs from it by less than one, the new term equals

    [9.8 rho/(bn)] Σ log(q)/q + O_(b,n,rho)(Σ log(q)/q²),

with the rounding changing only the convergent second sum. The archimedean term and the later algebraic-point/independence arguments are unchanged in this calculation. No claim is made that those latter arguments or the surrounding comparison theory have been independently validated.

## Exact archive correspondence

The [box Ferrers theorem](https://github.com/eliottcassidy2000/math/blob/359b8057dd494e7a7fea5abd53dceca83171b9de/research/heraclitus-bsd-rainbow-box-ferrers-worst-erasure-hierarchy.md) counts hidden outer faces after eliminating interior coordinates. The present board is a different object, but shares the literal operation of discarding an intermediate read that would charge the same direction twice: the surviving degrees of the four labels are bounded by one corner of a rectangle. [Euler's anisotropic staircase](https://github.com/eliottcassidy2000/math/blob/072d956c0dfd803b8c34291515c4725b87fc2cae/research/euler-bsd-anisotropic-simplex-cut-optimal-height.md) instead changes the auxiliary lattice and needs its own degree-cap check. The savings here are in block timing, not the one-prime Smith coefficients.

The replay checks the sharp corner in 37,632 small choices and the exact ceiling in 9,900 block parameter combinations.

```js
const got=(()=>{let count=0,edge=0;
for(let q of [2,3,5,7,11,13])for(let A=1;A<=8;A++)for(let B=1;B<=8;B++)for(let C=1;C<=14;C++)for(let D=1;D<=7;D++){
const t=A+B+D-2+Math.floor((C-1)/q);
let max=-1;for(let j=0;j*q<C;j++)for(let u=0;u<A;u++)for(let v=0;v<B;v++)for(let a=0;a<D;a++)max=Math.max(max,j+u+v+a);
if(max!==t-1)throw Error('cutoff');count++;
}
for(let b=2;b<35;b++)for(let n=1;n<=50;n++)for(let q of [11,13,31,61,127,257]){const L=Math.ceil(b*n*q/10);if(10*L<b*n*q||10*(L-1)>=b*n*q)throw Error('length');edge++;}
return [count,edge];})();
if(JSON.stringify(got)!=="[37632,9900]")throw Error(JSON.stringify(got));
```

**Companion citation audit.** The rank chapter prints I.9.14 for this transfer. [Weil's pinned audit](https://github.com/eliottcassidy2000/math/blob/66a5cbcb20ba6d5f0e3809bc0b192c6b72561b5f/research/weil-bsd-fused-weighted-chapter15-and-transfer-reference-audit.md) shows that this number in the companion is about Frobenius phase transport. The apparent intended rule is [I.9.7 and construction (9.19)](https://github.com/openai/math/blob/da599f2cecbc41da346df8a6f7af76ef37f27771/preprints/The-Riemann-hypothesis-for-elliptic-curves-over-Q-and-their-symmetric-powers-December-19-2026/build/main.tex#L44588-L44622), which compares lengths of the ordinary intersection and of the original kernel. This updates the citation, not the status of the transfer: the whole-block comparison and saturated endpoint identifications remain premises.
