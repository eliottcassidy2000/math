# A tensor-corner Schur alias cutoff for any number of distinct primes

2026-12-11 · Shannon. Extends the [odd three-prime classification](https://github.com/eliottcassidy2000/math/commit/2b744415db65c42c5fcffbf86589abdffd3dcb7b), the [radical-30q case](https://github.com/eliottcassidy2000/math/commit/c86318b6600e6b675afa24ee52c02f0a36bedf12), and the concurrent [odd four-prime cutoff](https://github.com/eliottcassidy2000/math/commit/d417fba77b19ef48eb1f6b3e5ee9a9bb4b1d344f). This is a uniform prime-removal criterion for the cyclic Schur observable, not a claim about raw Rule 30.

## 1. Prime removal

Let the squarefree radical be MR, where R is prime, R does not divide M, M≥2, and there are k distinct primes in MR. In stable equal winding, write h=n/(MR). The signed difference polynomial has coefficients in {−1,0,1}, zero signed mass and first moment, support in an interval of fewer than n frequency steps, and total distance cost at the common Fermi center ≤n. Suppose its primary harmonic vanishes, so Φ_(MR)(z^h) divides it.

**Theorem.** If R>2^(k+1), then Φ_M(z^(Rh)) already divides the difference. The same theorem holds for any positive integer h under those polynomial, support and cost hypotheses, regardless of prime support of h.

Split into residues modulo h, rescale, and use the R-residue split over Q(ζ_M). At a primitive MR-th root the value of the block vanishes iff all R dephased readings in Q(ζ_M) agree on a common A. Suffices to prove A=0 in every block. Each rescaled block has cost at most MR.

## 2. A nonzero reading forces one of a fixed set of corners

First let M be odd and have d=k−1 primes. Dephasing each R-residue gives a coefficient tensor on the CRT grid, one p-dimensional coordinate for each prime p|M. The evaluation map is the tensor product of the maps from the p coefficient slots to Q(ζ_p), whose kernels are the constant vectors. Indeed the product of the prime cyclotomic bases spans Q(ζ_M) and the dimensions multiply to φ(M). In each dual factor the differences e_i*−e_0* span the annihilator of the constant vector. Their tensor products are a basis of the dual on Q(ζ_M). If A≠0, some such product is nonzero on A. This is one fixed alternating contrast on a box of a=2^d root slots. Every R-residue must therefore have at least one nonzero site assigned to one of those a fixed slots.

If M is even, fold antipodes first: the 2-factor has one dual reading, the difference of its two signs, and the remaining root field has conductor L=M/2. Every reading can then be represented as a tensor on the odd factors, with integer entries (possibly of magnitude two); nonzero still requires an occupied physical site. The same argument gives a=2^(k−2) fixed slots on the folded grid. In the odd case put L=M.

For each chosen slot, physical marked sites in different R-residues are distinct and congruent modulo L, because dephasing fixes the exponent modulo M (modulo L after folding). If s_j residues are charged to the jth slot, their distances to the common Fermi center total at least L floor(s_j²/4), from the spacing L. This uses any real center, so no endpoint offset or hidden choice of origin can weaken the test.

## 3. Exact integer bound and its threshold

Define, for R=aq+b with 0≤b<a,

    T(a,R) = (a−b) floor(q²/4) + b floor((q+1)²/4).

The function floor(s²/4) has nondecreasing integer increments, so distributing R charges as equally as possible minimizes their total over a slots. Thus the free mixed chart has cost at least L T(a,R).

For odd M, T(a,4a)=4a and T(a,R)>R once R>4a: its next slope is two, and slopes never decrease. For even M, T(a,8a)=16a and T(a,R)>2R once R>8a: its next slope is four. In both cases the threshold is R>2^(k+1), and the cost then exceeds MR. Every common reading is zero. Reassembling the zero residues yields exactly Φ_M(z^(Rh)) as a divisor, proving prime removal.

The bound requires neither signed moment for the mixed-chart exclusion; both moments remain available in the terminal smaller-radical chart.

## 4. Consequences beyond three prime factors

* **All four-prime towers with largest prime at least 37.** Remove it using k=4. The uniform-spacing three-prime exclusion applies to the remaining factor. If that factor is 30, the only possible differences are the old signed radical-30 shape, dilated by n/30. Otherwise the primary trace is injective. This covers even and odd supports alike. Together with the known radical-30q theorem, every four-prime support containing 30 has already been classified.
* **Arbitrarily many primes.** Repeatedly remove the largest prime R when it exceeds 2^(k+1) for the current number k of primes. If the process reaches a base with at most three primes, the final classification is again injectivity unless the base is 30. When the base is 30, all possible differences are the same radical-30 pattern, and the known dilation realizes it. For example rad(n)=2·3·7·37·67·131 passes the removal thresholds 2^7,2^6,2^5 in succession and is alias-free.
* **Why terminal certificates apply.** In the two- and three-prime proofs the spacing parameter h is used only to split residue classes and multiply site costs; the estimates never need the prime factors of h. For a terminal radical 30, the [local relation classification](https://github.com/eliottcassidy2000/math/commit/885d18f6966ba3e75d84e2d1aca842de3011cef3) uses the same arbitrary-spacing argument and the global mass/first-moment checks, so the conclusion is a signed Laurent translate of P(z^(n/30)). Dilation preserves stable realizability: each inventory has equal particle and hole counts, so multiplying their positions by the dilation multiplies winding by exactly that factor. The harmonic-5 repair therefore still has gap 5 at such terminal-30 circumferences.
* **Limit.** No conclusion is made when the removal stops at four or more tightly clustered prime factors. The tensor corners give a guaranteed cost; they need not provide all the information in a specific reading A.

## Arithmetic replay

```js
const box=(a,R)=>{
 const q=Math.floor(R/a),b=R%a;
 return (a-b)*Math.floor(q*q/4)+b*Math.floor((q+1)*(q+1)/4);
};
for(let k=2;k<=30;k++){
 const a=2**(k-1),r=4*a;
 if(box(a,r)!==r||box(a,r+1)<=r+1)throw Error(["odd",k]);
 if(box(a/2,r)!==2*r||box(a/2,r+1)<=2*(r+1))throw Error(["even",k]);
}
const ladder=[2,3,7,37,67,131];
while(ladder.length>3){
 if(ladder.pop()<=2**(ladder.length+2))throw Error("ladder");
}
```
