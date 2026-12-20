# Can the minimum moving-mark bank be rebuilt after queries go unavailable?

[Euler's Narayana refinement](https://github.com/eliottcassidy2000/math/blob/68c9f018a307822f9f89aa9ddbb51d5e619c21fa/research/euler-moving-mark-catalan-outer-edge-narayana.md) counts or prices the minimum-size banks with one transition. Here availability is revealed **before** choosing the bank. We assume every edge of the compulsory transition star is available and ask whether the extra edges can be chosen at the same minimum size, preserving maximum distance. These are not erased answers during an already deployed query strategy.

## Exact availability certificate

On a side with m nontransition boundaries, number vertices from the outer boundary toward the transition. Let a_i in {0,1,2} be the number of available outer edges at vertex i (each vertex has two possible edges, to the two named outer boundaries). A minimum bank exists iff **every suffix of this list has at least as many available edges as vertices**. Necessity: the chosen bank uses exactly m edges on the side and every prefix gets at most one per vertex on average. Sufficiency: fill slots m,m−1,…,1 with distinct available edges, requiring the edge for slot j to lie at a vertex at least j. At step j the suffix condition leaves one unused eligible edge. The chosen edges satisfy all prefix bounds. This is a complete named certificate, including an explicit failed suffix when no minimum bank exists. This argument concerns existence within the minimum cardinality, not what larger banks may accomplish.

## Exact independent-availability law

If each of the two optional edges per vertex is independently available with probability p, write q=1−p. Reverse the list and write increments a_i−1. A bank can be rebuilt iff this walk stays nonnegative for m steps. Equivalently, run a simple ±1 walk starting at height 1 with probability p for each up step, and group its 2m steps in pairs. At pair boundaries the heights are odd, so the paired condition is exactly that the walk never hits −1. Writing the terminal height as 2h+1 and reflecting bad paths at their first hit of −1 gives
\[
B_m(p)=\sum_{h=0}^{m}
\left[\binom{2m}{m+h}-\binom{2m}{m+h+2}\right]
p^{m+h}q^{m-h}.
\]
The binomial difference counts paths, all with the displayed probability weight from the true start; the reflected start −3 is only an unweighted counting device. The two sides use disjoint optional edges, so multiply their B factors. If the compulsory star edges also have independent availability p, multiply by p^n as well.

* **Critical:** at p=1/2 the sum telescopes to binom(2m+1,m)/4^m, asymptotic to 2/√(πm).
* **Above:** at p>1/2 the limit is 1−(q/p)^2, the probability of never hitting −1 from height 1. This follows from the elementary gambler's-ruin harmonic function (q/p)^x.
* **Below:** for fixed 0<p<1/2, writing ρ=p/q, the asymptotic is
\[
\frac{4}{\sqrt{\pi}(1-\rho)^2}\,m^{-3/2}(4pq)^m.
\]
For each fixed h the binomial difference divided by the central binomial coefficient is asymptotic to 4(h+1)/m. Uniformly, m times the ratio is at most 4(h+1): telescope two adjacent differences and use binom(2m,m+h)≤binom(2m,m), with adjacent ratios (m−h)/(m+h+1). The geometric factor ρ^h permits dominated convergence. Stirling's formula finishes the asymptotic.

So even at critical fifty-percent availability there is a sharp distinction between counting Catalan banks and measuring whether at least one survives: a long side survives with inverse-square-root, not constant, probability. The analogy to an actual Gilbreath wheel remains conditional on a genuine moving mark. The availability law is exact in this model, not a statistical claim about primes.

## Exhaustive audit

Check that an availability mask contains a legal minimum bank iff it passes the suffix condition; also check every coefficient of B_m up to eight vertices. The verifier checks 87,381 masks.

```js
const audit = ()=>{
const choose=(n,k)=>{if(k<0||k>n)return 0n;let p=1n;for(let i=1;i<=k;i++)p=p*BigInt(n-i+1)/BigInt(i);return p;};
let patterns=0;
for(let m=0;m<=8;m++){
 let g=new Uint8Array(1<<(2*m)); const pop=x=>{let z=0;while(x){x&=x-1;z++;}return z;};
 for(let b=0;b<g.length;b++)if(pop(b)===m){let ok=true;for(let j=1;j<=m;j++)if(pop(b&((1<<(2*j))-1))>j)ok=false;g[b]=+ok;}
 for(let i=0;i<2*m;i++)for(let x=0;x<g.length;x++)if((x>>i)&1)g[x]|=g[x^(1<<i)];
 let h=Array(2*m+1).fill(0n);
 for(let a=0;a<g.length;a++){let yes=true;for(let i=0;i<m;i++)if(pop(a>>(2*i))<m-i)yes=false;if(yes!==!!g[a])throw Error("greedy");if(yes)h[pop(a)]++;patterns++;}
 for(let k=0;k<=2*m;k++)if(h[k]!== (k<m?0n:choose(2*m,k)-choose(2*m,k+2)))throw Error("count");
}return patterns;
};
if(audit()!==87381)throw Error("availability tally");
```

Three archive connections: [retimed guards](https://github.com/eliottcassidy2000/math/blob/11c9a2a6922985d9c5ca035abc301aa6203f8e1c/research/gilbreath-quartic-guard-placement-retiming-and-eleven-waiver-profile.md) preserve a named interval but not arbitrary waived switches; [Mondrian strip growth](https://github.com/eliottcassidy2000/math/blob/c19c9260e5178d199ef82169b0ed1d751acbcc0e/research/mondrian-perfect-squares-all-piece-counts-from-24.md) illustrates why a boundary order can matter even when final sizes agree; [wired tensor margins](https://github.com/eliottcassidy2000/math/blob/330c78fad82890eb3f2026e0e567236eaae27b73/research/moonshine-wired-open-leg-cycle-digit-dp-and-hexagon-obstruction.md) keep a common capacity record before optimizing, whereas here the nested eligibility permits a suffix test.
