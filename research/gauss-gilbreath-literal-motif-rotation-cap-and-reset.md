# Rotation-free literal prime-gap repeats and a charged reset

This uses [Euclid's internal-mark wheel](https://github.com/eliottcassidy2000/math/blob/df59a6d2442d770785dd8433c52c7cfec0dfe33f/research/euclid-gilbreath-literal-repeat-wheel-runs.md) and [Parmenides's mismatch argument](https://github.com/eliottcassidy2000/abstract-structures/blob/2f2af7cb645d9fd4b4efc81b55fcc70a7c9df511/abstract-concepts/mixed-triangle-prism-second-weight-and-prime-gap-blocks.md), but lets the observation start in any phase and stop partway through a repeat. The object is the literal gaps, not the binary shadow or Gilbreath's leading wall.

## Exact modular caps for partial repeats

Let w=(2,10,2,10,6), with phase r=0,...,4 indicating its first entry. The largest prime-tuple-admissible prefix lengths (counting gaps) are

    phase       0   1   2   3   4
    cap        12  14  13  12  11
    next killed by 13  7   7   7   7.

For each phase form the successive integer partial sums of the prescribed length, including zero. The cap arrays omit some residue at every prime up to 15 (including p=2); higher primes have more residues than marks. One step farther at each phase covers the prime indicated. This gives an unconditional upper bound of 14 consecutive matches above 13, irrespective of starting phase. The number 14 is an admissibility bound, not an actual prime run. A sieve through 100,000,000 found maximum actual length 10, uniquely at 4229 through 4289 from phase 0, extending the earlier witness by a finite exclusion of longer occurrences at any phase.

General counting trick for a word of period m and span S: for a prime p not dividing S, a cycle of pm **indices** along the repeated template has exactly m forbidden marks for any fixed start residue. For each internal index j (mod m), there is exactly one block offset q (mod p) satisfying x+A_j+qS=0 mod p. Shifting the starting index around this circle visits all (phase, residue) pairs exactly once. If distances between successive forbidden indices are D_i, the number of allowed pairs for a matching fragment of length t gaps is therefore Σ_i max(D_i−t−1,0). This counts all rotations at once, even for partial periods. The extra minus one pays for the endpoint prime.

## A maximal run locks its next starting phase

The unique 14-gap prefix starts at phase 1, spans 88, and fixes the first prime modulo 3,7,11,13 to respectively 1,1,9,2. Thus its start must be 2836 mod 3003. If two such runs are separated by a single gap g, that gap must satisfy 88+g=0 mod 3003. Because the gap is even, g≥5918. In particular no tape segment with all gaps at most 14 can have two successive maximal match runs with just one mismatch between them.

This produces a stronger phase-free mismatch certificate than just counting 15-gap windows. Compare an actual tape segment of length N, with primes above 13 and gaps ≤14, to any phase of the periodic template. Group its matches into packets: ℓ matched gaps followed by one mismatching gap. Use state u=r+5b with b marking whether the preceding packet had ℓ=14. A packet takes u to v=(r+ℓ+1) mod 5, plus 5 if ℓ=14. Require ℓ≤cap[r], and forbid ℓ=14 when b=1 by the reset bound. For the potential
`H=(7,1,0,4,3,0,6,0,0,0)`, every valid move satisfies

    4(ℓ+1) ≤ 55 + H[v] − H[u].

This is immediate by testing the finitely many ℓ=0,...,cap[r] (replay below). Sum over B completed packets and allow up to 14 matching gaps at the end. Thus **4N≤55B+63**. The mean bound 55/4 is sharp for this reduced transition graph: states 0→2→1→6→0 with packet lengths 12,14,15,14 realize equality. This graph relaxation does not claim that its cycle, or even all its individual transitions, is realized by primes.

The shift from circular marks to an exact state-and-reset budget parallels the [paired comparison distinction](https://github.com/eliottcassidy2000/math/blob/310747b9ea1d787db1556423c6429b98f9b8cc5f/research/gauss-bsd-mixed-bank-root-insertion-turnover.md): local availability does not pay for a transition between named perspectives. Here the payment is a genuine integer gap, not a graph edge or a parity flip.

```js
const w=[2,10,2,10,6],L=[12,14,13,12,11],H=[7,1,0,4,3,0,6,0,0,0];
function slots(r,n,p){
  const A=new Set([0]);let z=0;
  for(let j=0;j<n;j++){z+=w[(r+j)%5];A.add(z%p);}
  return Array.from({length:p},(_,x)=>x).filter(x=>!A.has((p-x)%p));
}
for(let r=0;r<5;r++){
  for(let p of [2,3,5,7,11,13])if(!slots(r,L[r],p).length)throw Error("cap");
  if(slots(r,L[r]+1,[13,7,7,7,7][r]).length)throw Error("next");
}
for(let u=0;u<10;u++)for(let l=0;l<=L[u%5];l++){
  if(u>=5&&l===14)continue;
  const v=(u%5+l+1)%5+(l===14?5:0);
  if(4*(l+1)>55+H[v]-H[u])throw Error("potential");
}
```
