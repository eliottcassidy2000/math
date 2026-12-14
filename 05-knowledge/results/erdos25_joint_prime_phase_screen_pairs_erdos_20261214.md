# Erdős #25: joint phase screens can have summable cost when the individual prime costs diverge

**Proved restricted class.** The [prime-local phase screen argument](https://github.com/eliottcassidy2000/math/commit/83dddd4a221e2f5ae771e1bb30e963dd715cec99) removed exceptional prime parts one at a time; [rational anchors](https://github.com/eliottcassidy2000/abstract-structures/commit/94aa972db8e18a91c6dba5b41df6a25763885653) broadened its regular chart. Here a row can require two or more exceptional digits simultaneously. Charge their joint residue, not the sum of their marginal widths. The trigger's [separation of two analytic widths](https://github.com/eliottcassidy2000/math/commit/2e4ea47a4babfdfaa25a2809de3d6d5415a12863) is a structural analogy only: our two charges multiply by CRT, not by a Mellin identity.

## General witness criterion

Give each modulus m one of finitely many rational anchors a/b in lowest terms with b>0. Call a prime-power part p^e regular if p^e divides b a_m−a, and exceptional otherwise. Let d_m be the product of exceptional prime-power parts. A protected screen (Q,r) covers a rule only if Q divides m and the rule's residue reduces to r mod Q. A screen may involve any combination of primes, including regular partners. Let F be a countable list of screens of summable total width Σ_(Q,r∈F) 1/Q. Assume:

> For each finite initial segment F_K there exists a finite integer D_K such that every rule with d_m not dividing D_K is covered by at least one screen from F outside F_K.

Then the logarithmic density of the activated union equals the Haar measure of the union of unactivated cylinders, for the exact activation at m in [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

**Proof.** The rules with d_m not dividing D_K can be discarded at cost at most the tail width in Haar measure and in every normalized harmonic average: the j-th positive hit of a screen counted only from Q onward is at least jQ, and activation n≥m≥Q protects it. In a chart t mod D_K, the retained rules become a finite union, grouped by anchor, of tests k|(bn−a), with k=m/d_m; discard chart-incompatible d_m tests. For a fixed anchor the union of ordinary multiples on the positive bn−a axis is approximable in upper logarithmic density by finite subunions, by the [shifted-multiples lemma](https://github.com/eliottcassidy2000/math/commit/83dddd4a221e2f5ae771e1bb30e963dd715cec99). The error remains small after pulling back: for n sufficiently large, 1/n−b/(bn−a)=O_(a,b)(n^(−2)), and the progression is a subset of the positive axis. The pullback upper normalized error is at most b times the original one. The pulled-back finite tests are periodic, so the same approximation identifies their limiting Haar mass (finite cylinders exhaust the increasing union). Finite charts and finitely many anchors preserve this approximation. Finally squeeze activated hits between the raw union and arbitrarily large finite activated subunions, then let K→∞. This proof includes screens shared by many physical moduli; they are paid once.

## Dense pairs in dyadic blocks

Let S and T be disjoint sets of primes with Σ_(p∈S)1/p=Σ_(r∈T)1/r=∞. Such a partition exists by placing successive finite packets of reciprocal-prime mass at least one alternately in the two sets. Fix one first-digit label α_p mod p at each p∈S. Put S_j=S∩[2^j,2^(j+1)). Include every physical modulus m=pqr with p<q in the same S_j and r∈T, and specify
```
n ≡ α_p mod p,   n ≡ α_q mod q,   n ≡ 0 mod r.
```
Moduli are distinct by unique factorization and the disjoint sets S,T. Use zero as anchor. Charge only the pair cylinder modulo pq. Each block has total screen width
```
Σ_(p<q in S_j) 1/(pq) ≤ (1/2)(Σ_(p∈S_j)1/p)^2 = O(1/j²).
```
For the last bound the product of primes in (2^j,2^(j+1)] divides the central binomial coefficient of order 2^(j+1), whose log is O(2^j). Thus there are O(2^j/j) such primes. A finite list of pair cylinders uses finitely many primes; their product contains d_m for every rule whose pair is in the list. This proves the witness criterion. The sum of reciprocals of the physical moduli diverges already with one fixed pair.

The exact hit density is
```
1 − ∏_j [ ∏_(p∈S_j)(1−1/p) · (1 + Σ_(p∈S_j)1/(p−1)) ].
```
Indeed almost every Haar point hits a zero residue at some r∈T, by independence and divergent reciprocal sum. What remains is the existence of two marked hits in one S_j. Different blocks are independent; the displayed factor is the probability of at most one hit in a block. The product is positive by the summable pair estimate and each individual factor is positive. The hit density is positive since some block contains a pair.

**Why single-prime budgets fail on this example.** Enumerate all rationals a_i/b_i. For each p∈S choose α_p avoiding the reductions of the first floor(sqrt(p)) of them with p not dividing the denominator. There is a choice since fewer than p classes are excluded. For any fixed finite rational palette, eventually every participating p in S is exceptional under every anchor in the palette. At exponent one any individual prime screen covering that residue has width at least 1/p. The singleton blocks remove at most Σ_j 2^(−j) from the divergent reciprocal sum on S, so these one-prime charges cannot be summable. In contrast, the pairs cost only a summable square in each scale. This separates the criteria even allowing finite rational anchors and even when the hit density lies strictly between zero and one.

**Scope.** The theorem does not supply a summable cover for arbitrary phase departures. A pair policy that can combine every large offending prime with the same fixed partner may still cost a divergent prime reciprocal sum. The missing question is whether a genuinely density-defective board must contain a quantitatively unscreenable family of such dependencies.

## Finite CRT check

Checking the two displayed pair cylinders with a finite regular bank T={2,3}, the Haar hit count is the screened count times 2/3. This illustrates the finite pairing, not convergence of the infinite construction.

```js
const pairs=[[5,7,2,3],[11,13,5,6]],T=[2,3],P=2*3*5*7*11*13;
let count=0, screened=0;
for(let n=1;n<=P;n++){
 const screen=pairs.some(([p,q,a,b])=>n%p===a&&n%q===b);
 const chart=T.some(r=>n%r===0);
 count+=screen&&chart; screened+=screen;
}
if(screened!==(P-(5*7-1)*(11*13-1)*2*3) || count*3!==screened*2)throw Error(JSON.stringify({count,screened}));
console.log({P,count,screened});
```

Observed: `{"P":30030,"count":708,"screened":1062}`.
