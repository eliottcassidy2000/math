# Four-phase Gilbreath rails: exact fixed-wheel cost and a smaller all-wheel construction

**Proved, for the forced four-phase shape.** Consider n marked vertices with periodic half-gaps g,g+d,g,g−d, where 15|g, 0<d<g and gcd(d,15)=1. This is the [closed wheel-15 address](https://github.com/eliottcassidy2000/math/commit/ad3e74f61f65d9709dbd1c4caaa6c6bb8dd90fcc), after fixing the first phase to the equal-residue pair. Let G(n) be the least such g for which the offsets are admissible at every prime, meaning they omit at least one residue at each prime. Then

    exp((1/3+o(1)) n) ≤ G(n) ≤ exp((1/2+o(1)) n).

For indefinite survival against a fixed full wheel through y≥5, the exact minimum maximum half-gap in this shape is the odd primorial through y, plus one. Neither result predicts an unconditional run of consecutive primes.

## Lower bounds

If ℓ≥7, ℓ∤g, the four-phase spacing result gives at most 3ℓ−3 consecutive surviving vertices regardless of start phase. Thus every odd prime ℓ≤(n+2)/3 divides g; 3 and 5 already divide it by hypothesis. In particular log G(n) ≥ θ((n+2)/3)−log 2 for large n.

At a fixed odd wheel through y, every prime of the wheel must divide g for an infinite tape: a prime not dividing g makes each phase a full orbit because one period advances by 8g. Conversely if all divide g, at each prime the offset set contains only 0 and 2d. These two offsets omit a residue, and the CRT chooses a single start avoiding every wheel prime (choose it odd as well). The smallest center g is therefore the entire odd primorial, and d=1 realizes the least maximum half-gap g+1. This exponential barrier applies only to the deterministic shape, not the full [wheel gap-state graph with a linear fence](https://github.com/eliottcassidy2000/math/commit/46f2a99a000c81c703b6811e2ea9a0547c18483e).

## Upper bound: split the primorial rather than putting it all in g

For n≥5 let Q be the product of odd primes at most n, and P the product of those at most (n+5)/3 together with 3 and 5 (each taken once). Move primes from Q/P into P until P≥√Q, and put R=Q/P. If the initial P already exceeds √Q, no move is needed; otherwise the final P≤n√Q because the last moved prime is at most n. Set g=8P. Choose a positive m coprime to 15 in the open interval (g/R,2g/R), possible because it has length g/R≥8. Put d=2g−mR. Then 0<d<g and gcd(d,15)=1.

* For an odd ℓ|P the four phase offsets reduce to just 0 and 2d. At 2 they reduce to a single residue.
* For an odd ℓ|R we have ℓ∤g and d/g=2 mod ℓ. The exact wheel gap result gives a zero-free gap of 3ℓ−3 vertices, at least n+3 by the initial cutoff. Among the first four positions of that gap there is one with the required starting phase. A translation by a multiple of four is the same as a choice of starting residue mod ℓ, so we can keep **the same initial phase** at every prime without losing admissibility.
* Primes greater than n cannot be covered by n offsets.

This gives the explicit upper bound 8 max(P_initial,n√Q). The asymptotic exponents use only the [prime number theorem in θ form](https://pmc.ncbi.nlm.nih.gov/articles/PMC1063042/pdf/pnas01544-0034.pdf#page=2). The naive construction that puts every odd prime through n in g has exponent one, not one half.

Example: 24 marked vertices can take g=105,d=32. The omitted-start condition is equivalent to the offsets omitting a residue modulo each prime ≤24. Direct counts of distinct offsets at p=2,3,5,7,11,13,17,19,23 are supplied by replay:
    
    const g=105,d=32,n=24;
    const c=[0,2*g,4*g+2*d,6*g+2*d];
    const p=[2,3,5,7,11,13,17,19,23];
    for(const q of p) {
      const r=new Set(Array.from({length:n},(_,i)=>(8*g*Math.floor(i/4)+c[i%4])%q));
      if(r.size===q) throw Error('inadmissible');
    }

The center 105 is optimal at 24 because 15|g and the cutoff at 7 forces 7|g. At this center 32 is the first eligible d by the same finite test.

**Conditional consecutive-prime transfer.** As in the [separate alternating two-phase branch](https://github.com/eliottcassidy2000/math/commit/06424be0aab4801769995ef654e8559882c96749), assign a fresh prime larger than the offset range to each unmarked interior offset. Choose the starting residue to kill that offset; no such prime kills a marked one. The CRT combines the required residues, and Dickson then gives actual consecutive-prime occurrences on the resulting progression of starts. This implication is conditional. The unconditional result is exact admissibility and an upper bound on the least possible center g, not a solved prime-gap problem.
