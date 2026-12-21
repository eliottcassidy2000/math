# A six-clock hiding in the tree of triangles

This is an independent consequence of the closed-walk series in [The Angry Bird, Theorem 7.2(c)](https://hexagonmath.org/2612.03566v1), and an extension of the archive's [marked Rule 90 shadow of 78,557](https://github.com/eliottcassidy2000/math/blob/ee601c9f503fcb066c8493fa3b0a25152cb930f9/research/sierpinski-78557-exact-arithmetic-rule90-shadow-fiber.md). It does not use the source's categorical proof for its combinatorial claim about the series.

Let C be the Catalan series, s=t+t², D=s C(s), and A=(1−t² C(s))⁻¹. The return coefficients a_n are periodic mod 2 with least period 3 (the word 101), and eventually periodic mod every 2^k, k≥2, with least period exactly 6. In fact the stable tail is antiperiodic at shift 3. It starts by index 2k−3 for k≥2; the least index for period 6 is deg(D mod 2^k)−1. Here polynomial degree is taken after reducing coefficients.

**Proof.** The Catalan equation gives D−D²=t+t². Multiplying the denominator after writing A=(1+t)/(1+t−tD) by 1+tD yields

    A=(1+tD)/(1+t³).

Over F₂, D(s)=Σ_{j≥0}s^(2^j) with s=t+t²; each term becomes t^(2^j)+t^(2^(j+1)). Adjacent rows cancel by precisely the XOR used on dyadic powers of Pascal's Sierpiński triangle: D=t. Thus A=(1+t²)/(1+t³), giving the word 101. Over the integers write D=t+2B; then B=t²+2tB+2B². Expand by rooted ordered trees with unary and binary internal nodes. A tree with u unary and b binary nodes has coefficient 2^(u+b) and monomial degree 2+u+2b. In modulo 2^k for D, only trees with u+b≤k−2 survive; hence deg D≤2k−2. The polynomial (1+t³)A gives eventual shift-3 negation. More exactly (1−t⁶)A=(1−t³)(1+tD), whose highest nonzero degree is deg D+4 even over Z/2^k, because the leading multiplier is −1. This proves the least onset for period 6. Mod 4, D=t+2t², and the tail by residues 0..5 is (3,0,1,1,0,3). Reduction mod 2 forces any eventual period to be a multiple of 3, and mod 4 rules out 3; hence 6 is least for all k≥2.

**What the six-clock forgets.** Delete 37 from the [period-36 Selfridge cover](https://github.com/eliottcassidy2000/math/blob/ee601c9f503fcb066c8493fa3b0a25152cb930f9/research/hardy_sierpinski_78557_exact_period_78_audit_20261213.md). The only hole is 27 mod 36, but 33 mod 36 is covered by 19. For any fixed dyadic precision, at sufficiently large exponents n≡27 mod 36, the *whole aligned future return sequence* at n and n+6 agrees at that precision, while the two covering statuses in the bank without 37 differ. This rules out using any finite dyadic depth of that return sequence alone to detect the missing guard. It says nothing about unbounded precision, winning a different prime cover, or minimality of 78,557. Compare the archived marked Rule 90 evolution, which loses the four-periodic part on the same 36-cycle; this is a different quotient, by six rather than by the Rule 90 kernel.

```js
function replay(N,M) {
 const d=Array(N).fill(0), a=Array(N).fill(0);
 a[0]=1;
 for(let n=1;n<N;n++) {
   let s=+(n===1||n===2);
   for(let i=1;i<n;i++) s+=d[i]*d[n-i];
   d[n]=s%M;
   a[n]=((n>=3?-a[n-3]:0)+(n===1?0:d[n-1])+M)%M;
 }
 return {a,d};
}
for(let k=1;k<=8;k++){
 const M=2**k,{a,d}=replay(512,M);
 const deg=d.findLastIndex(x=>x!==0), start=deg-1;
 if (start>Math.max(0,2*k-3) || a.some((x,n)=>n>=start&&n+6<a.length&&a[n+6]!==x)) throw Error('clock');
 if(start && a[start-1]===a[start+5]) throw Error('start');
 console.log(k,start,a.slice(36,42).join(','));
}
const primes=[3,5,7,13,19,73];
const misses=[];
for(let n=0;n<36;n++){
 if(primes.every(p=>(78557n*2n**BigInt(n)+1n)%BigInt(p)!==0n)) misses.push(n);
}
if(misses.join()!=='27'||(78557n*2n**27n+1n)%37n!==0n)throw Error('seam');

```

## Linked batch: what each source reports and where to check it

I matched all 18 URLs to document titles. The AIRR URLs were not in the order of the numbered list; the polynomial-factor PDF is not the spherical-design paper. These are source-reported results, not an independent verification of their analytic, geometric or formal proofs. Lean checking of finite arithmetic is not a full formalization of a proof.

| Source | Method and scope |
|---|---|
| [Allcock's 13-ball](https://hexagonmath.org/pdf/2612.02866v1) | Six marked strata and central words; glue restricted finite covers along mirror divisors and extend via Lefschetz. The hard step is carrying the marked restrictions through three ascents, to produce nontrivial monodromy in the known dichotomy. This is not an automorphism-tower recurrence. |
| [Helson zeta functions](https://hexagonmath.org/2612.04686v1) | Radial interpolation selects prime phases simultaneously and imposes a prescribed graph of mixed prime-sum convergence. These are constructed coefficients, not constraints on adjacent primes or automorphic Ramanujan. |
| [Grassmannian mirror fibres](https://hexagonmath.org/2612.04183v2) | Separate quantum characters, use periodic branes and Koszul stabilization to retain determinant holonomies, then lift a local comparison to a family over affine bases, including nonreduced ones. The claim is at q=1. |
| [Pythagorean Beanstalk](https://hexagonmath.org/pdf/2612.04400v1) | Unrestricted integral-hypotenuse closure from [1,n]. A polynomial ceiling would produce additive prime prices. A Gaussian-prime sieve and semiprime uniformity force a triple violating them. The fourth moment of leaf labels is subcubic in the root; a conservation identity for their squared labels does not yield bounded-length Pollock representations. |
| [Angry Bird](https://hexagonmath.org/2612.03566v1) | Finite skein checks in a graph planar algebra, then an algebra-generation argument identifies endomorphism blocks with path spaces. Excursions give the Catalan substitution used above. |
| [Random graph isomorphism](https://xuda-ye-math.github.io/Graph-Linear/Paper/main.pdf) | Two color-refinement passes, followed by sparse-core naming or dense-block complementation and exact fallback. The near-linear guarantee is a distribution-dependent runtime, not a worst-case bound for tournament isomorphism. For example all vertices of a regular tournament keep the same color under any number of ordinary in/out color-refinement rounds begun with one color. |
| [Integer polynomial factorization](https://xuda-ye-math.github.io/Polynomial-Integer-Factor/Paper/main.pdf) | Good-prime local factors, one or two random projections at chosen precision, reconstruction and exact verification. This concerns polynomials over the integers, not factoring integer moduli. |
| [Spherical 7-designs](https://airr.science/papers/ARR-2026-6MTXX8RVF581WV7R/) | Rank-20 projector yields a three-point determinant test. Six forced neighbors give a planar obstruction through size 22; almost-opposite pairs and a 292-leaf Bernstein certificate handle 23. McLaren's rule supplies the upper bound of 24. The finite certificate and geometric implications are separate. |
| [Bourin norm product](https://airr.science/papers/ARR-2026-05P6KGECZD9MSVRH/) | A weak-majorization chain for monotone nonnegative function pairs compares eigenvalues of Hermitian parts and singular values; powers recover the norm inequality. The certificate also uses a scaled noncommuting 3–4–5 PSD example. |
| [Translative kissing number](https://airr.science/papers/ARR-2026-7EWFZHEYKJ8HXA69/) | Charge contact vectors to signed coordinate pairs and triples, then couple the equality cases; reported optimum 40 for translates of the 4D cross-polytope. Pair intervals and ordered minima are the local constraints, not generic Euclidean sphere kissing. |
| [Regular tetrahedra](https://airr.science/papers/ARR-2026-2QJJAD5Q0B80A9NN/) | Four weighted disk probes near indexed edges, local geometric bounds, then a joint counting inequality to charge uncovered volume; reported upper density 0.9999935 for congruent tetrahedra. Lean checks selected arithmetic, not geometric coverage. |
| [Conditioning sign matrices](https://airr.science/papers/ARR-2026-0WQMXGMY9392HVQH/) | Group-developed blocks give order 18 with condition number 2 and order 30 with 11/6; a Sturm certificate bounds order 22 below 1.5114. Sharp Rayleigh bounds for particular matrices are not lower bounds over all sign matrices. |
| [Contact process](https://airr.science/papers/ARR-2026-4699G3EBEQ88P9R9/) | Product of two tridiagonal matrices produces a bounded generator supersolution by cancellation inside infected intervals. Gap bounds reduce to a cubic root below 1.847, using the per-neighbor rate. |
| [Square polyomino constant](https://airr.science/papers/ARR-2026-79FHZH8EHS8ZDR4C/) | Frontier partitions majorize extensions by products over residual components. A radius hierarchy converges, with a finite rational certificate giving the bound below 4.245; the geometry of decomposition is outside the arithmetic checker. |
| [Berry–Esseen](https://airr.science/papers/ARR-2026-76EK2VHWCA8B3RWX/) | Uses the same variance-weighted moment law in both pieces of the Fourier smoothing estimate and a mean-zero correction; the finite checks support the claimed 247/500 constant. The smoothing reduction and enclosure are separate from the Lean portion. |
| [Robbins expected rank](https://airr.science/papers/ARR-2026-74GXCZQRXA9J78TT/) | Three-valued rejected-offer history priced against a hyperbolic reference threshold, followed by integral upper/lower enclosures. The claim is a lower bound on the limiting optimum, not an optimal stopping rule. |
| [Cubic dimers](https://airr.science/papers/ARR-2026-70E2TBKE9Z9NASWA/) | Variational matching-layer trial vector, transverse variational step, and periodic trace denominator bound yield a strip-matrix certificate for entropy above 0.449716; finite scan and limit passage need separate checks. |

One supplied preprint is cryptanalytic and is outside this digest. No extrapolation from a finite certificate, source-reported theorem, or numerical echo is made to Gilbreath, the Riesel problem, or the minimal Sierpiński number.
