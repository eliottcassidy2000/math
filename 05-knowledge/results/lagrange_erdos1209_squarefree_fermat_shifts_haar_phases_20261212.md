# Erdős #1209(iii d): exact synchronized sieve for Haar-random shifts

[The integer conjecture](https://conjectures.io/problems/erdos1209-erdos-1209-parts-iii-d) asks for one natural number n for which n+2^(2^k) is squarefree infinitely often. The squarefree progression discussion gives a different, tractable test: sample a single shift from all square residue rings at once. This model allows an exact asymptotic on the synchronized iteration clock. It does not produce a natural n.

Write X_k=2^(2^k). Fix the shift to be 1 modulo 4, and independently at every odd prime p let its residue N_p be uniform modulo p². For an integer shift these coordinates would all come from that same integer; here they are Haar residues on the product. A time k survives if N_p+X_k is nonzero mod p² for every odd p. The prime 2 does not obstruct for k≥1.

## Almost-sure time frequency; no infinite-only obstruction almost surely

For each odd p, let d_p=ord_(p²)(2)=2^(α_p) m_p with m_p odd, and define T_p=ord_(m_p)(2), with T_p=1 for m_p=1. The sequence X_k mod p², from k=α_p onward, has exact period T_p: equality of two values is equality of exponents modulo d_p, which once k≥α_p is equality modulo m_p. Extend this eventual cycle periodically to all integer times.

For the primes p≤Y, let D_Y(N) be the exact surviving fraction of phases in one period of the joint clock, the least common multiple of the T_p. Equivalently use a Haar-random time on the profinite integer group so that every finite common period is uniform. Then D_Y decreases to a limit D∈[0,1].

**Theorem.** Almost surely the sequence of actual surviving times k has natural density D. Also, up to a null set, D=0 if and only if some finite set of primes already covers every sufficiently late time. For each finite prime bank P, conditionally on its shift residues,
```
E[D | (N_p)_(p∈P)] = D_P · ∏_{odd p∉P}(1−1/p²).
```
In particular E D = 8/π² on this odd-prime slice, and the probability of a positive surviving density is at least 8/π².

**Proof.** In the eventual-cycle model, the time shift is measure-preserving on the independent residues. At p, permute the T_p forbidden values so that the residue tested at time k moves back to the one tested at k−1 and fix all other values. The product of these permutations is measure preserving, and time averaging the countable-prime survival indicator is an ergodic average. The pointwise ergodic theorem gives an almost-sure and L¹ limit. A finite-prime average tends to D_Y exactly; the L¹ difference between the finite- and all-prime averages is at most Σ_(p>Y)1/p², uniformly in the length of the average. Thus the all-prime limit is D.

The true time and extended phase can differ at p only if α_p>k. Since d_p divides p(p−1), such a prime satisfies p≡1 mod 2^(k+1), hence p>2^k. At a given p the probability that either of its two residue tests disagrees with the other is at most 2/p². The total discrepancy probability at time k is O(2^(−k)), a summable sequence. By Borel–Cantelli only finitely many such times occur almost surely.

For the conditional formula, fix one time in the Haar clock and use independence of the unread shift coordinates at that time, then integrate over clock phases. If D_P>0, conditionally the ratio D/D_P lies in [0,1], with mean the tail product. Its chance of being zero is at most one minus that product. Let P grow over the initial primes. This upper bound tends to zero, proving that D=0 without any finite cover is a null event. The expectation follows from the Euler product (with 2 omitted), and Pr(D>0)≥E D as D≤1.

## Two-time read: exact dependence from shared periods

For a finite prime bank P with joint period T, the exact second moment over the shift coordinates is
```
E D_P² = (1/T) Σ_{d mod T} ∏_{p∈P} (1−2/p² + 1[T_p divides d]/p²).
```
At two times a prime forbids either one shift residue (if the phases coincide) or two (if they differ). The law factors over the shift residues, but not over the clock phases. Expanding the product gives, for any subset S of clocks, a term supported on their simultaneous return with probability 1/lcm(T_p : p∈S). Replacing all clocks by independent phases uses 1/∏_(p∈S)T_p instead. Each coefficient is nonnegative, so that replacement systematically underestimates the second moment; it is strictly lower as soon as two periods share a factor >1. Already p=3 and p=5 have periods 2 and 4.

The construction says precisely what finite tests and Haar-random shifts can prove. Ordinary integers form a countable, Haar-null set in the residue product. The Borel–Cantelli estimate averages over random shifts, not a fixed integer shift, and does not bound its potentially unbounded square divisors. No implication for the integer existence conjecture follows without extra uniform control of those tails.

## Replay

Exact first and second moments over all 11,025 shifts mod 3²5²7², with periods 2,4,6.

```js
function period(p){
 const m=p*p;let x=2,k=0;const seen=new Map(),a=[];
 while(!seen.has(x)){seen.set(x,k++);a.push(x);x=x*x%m;}
 return a.slice(seen.get(x));
}
const primes=[3,5,7], cycles=primes.map(period), T=12, Q=primes.reduce((z,p)=>z*p*p,1);
let s1=0,s2=0;
for(let n=0;n<Q;n++){
 let H=0;for(let k=0;k<T;k++)if(primes.every((p,i)=>(n+cycles[i][k%cycles[i].length])%(p*p)))H++;
 s1+=H;s2+=H*H;
}
const pred1=primes.reduce((z,p)=>z*(p*p-1),1);
let pred2=0;for(let d=0;d<T;d++)pred2+=primes.reduce((z,p,i)=>z*(p*p-2+ +(d%cycles[i].length===0)),1);
if(s1!==T*pred1||s2!==T*pred2)throw Error("moment mismatch");
console.log({periods:cycles.map(x=>x.length),shifts:Q,survivorPhases:s1,survivorPairs:s2});
```
