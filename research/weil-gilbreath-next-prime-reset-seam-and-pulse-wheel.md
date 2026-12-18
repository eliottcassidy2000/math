# The next prime fixes the Gilbreath reset pulse

Consider a marked nondyadic full-range return after d equal **full** gaps A. By the [dyadic renewal rule](https://github.com/eliottcassidy2000/abstract-structures/blob/9a08a1634546cbbc2ab5d9f7789250a4dacad9b7/abstract-concepts/gilbreath-full-range-run-dyadic-renewal-and-prime-alphabet.md), the length-T return has pulse height B on exactly the submasks of K=T−1−d and A elsewhere, where T is the next power of two. There are w=2^popcount(K) pulse gaps. This note extends the [wheel through d+1](https://github.com/eliottcassidy2000/math/blob/9640fa03befc082cbee839d2ea11d9bf090a7d02/research/hardy-gilbreath-full-range-reset-prime-wheel.md) and the [local pulse Cayley graph](https://github.com/eliottcassidy2000/abstract-structures/blob/c389e17ae6d61e2abe2e84ad27a902371f569a9b/abstract-concepts/gilbreath-full-range-pulse-residue-cayley-graph.md) to a rigid boundary prime. It applies to marked full-range renewals, not an unmarked first failure of Gilbreath.

## Exact wheel at p=d+2

If p=d+2 is an odd prime and p does not divide A, the complete return has **exactly one** allowable initial residue and one allowable pulse residue:

    first prime before the d anchors ≡ A (mod p),
    B/A ≡ 1−T/w (mod p).

Necessity: the d+1=p−1 prime sites in the constant anchor have to occupy all nonzero residues of the p-wheel, so their first site is A and their last is −A. The final d gaps of the return are also all A. Thus the endpoint is again −A modulo p and the total return shift (T−w)A+wB vanishes. Divide by wA.

For sufficiency, normalize A=1 and set L=K+1=T−d, M=T/w. Let F(t) count submasks of K strictly less than t. Taking bitwise AND with K sends a uniform integer from 0,…,T−1 onto the uniform submask set and can only decrease it. Hence M F(t)≥t. Reflection of the submask set about K/2 gives F(t)+F(L−t)=w for 0≤t≤L, hence also M F(t)−t≤d. The integer representative −1+t−M F(t) of the return-site residue therefore lies in [−p+1,−1] throughout the pulse prefix. The last d steps of size +1 return from −p+1 to −1, never hitting zero. Sufficiency holds for this single wheel prime; it is not a statement of simultaneous primality. Checked all 76,122 pulse residues for the 166 primes 5≤p≤997, with A normalized to one.

## Depth five, anchor 30: no more than two complete pulses below 120

Here T=8, w=2 and the word is B,A,B,A,A,A,A,A. The primes 2 and 3 force 6|B; the 7-wheel forces B≡1 mod 7. Thus B≡36 mod 42; no full return is even wheel-admissible with pulse cap 18. Below 120 the only admissible candidates are 36 and 78. Their complete moves on the nonzero residues mod 5 form the diamond

    1 --36--> 3 --78--> 4,
    1 --78--> 2 --36--> 4.

There are no other edges, so any actual run starting above 7 has at most two such full pulses. Both orders give 21 gaps including the five anchor gaps, 22 prime sites, span 738, and survive **every** prime modulus. For either order the counts of omitted residues at p=2,3,5,7,11,13,17,19 are 1,2,1,1,1,1,2,4. Larger primes cannot be saturated by 22 sites.

This implies conditional sharpness for genuine consecutive-prime gaps, not unconditional existence. Choose a distinct prime greater than 738 for every *skipped* shift in the span and force that position composite by CRT; none of the required prime shifts is divisible by its assigned prime. The required linear forms on the resulting progression stay admissible. [Dickson's conjecture](https://www.cambridge.org/core/journals/journal-of-the-london-mathematical-society/article/abs/on-primes-and-powers-of-a-fixed-integer/13D0F25F270AFC4657C0F948D8A2FD12) would therefore make both patterns occur infinitely often. Independently a sieve through 50,000,000 (3,001,134 primes) found **no five identical consecutive gaps of any height**; the largest equal-gap string length was four (for instance four gaps of 30 from 9,843,019 through 9,843,139). Thus the finite scan contains no depth-five marked anchor at all.

## Exact finite stacked-wheel thresholds at this anchor

A state is the residue immediately after the five A anchors, with all six preceding anchor sites valid. Apply a labeled eight-gap transition, retaining the actual phase at all checked primes. Allow B up to H. The smallest H permitting arbitrarily long **wheel-admissible** pulse runs is the first H at which the finite graph has a cycle. It is not the first H for actual prime runs.

| Largest wheel prime | States | First cyclic pulse cap H | Edges just below H → at H | Longest path just below H |
|---:|---:|---:|---:|---:|
| 7 | 4 | 120 | 4 → 8 | 2 |
| 11 | 20 | 372 | 20 → 30 | 5 |
| 13 | 140 | 1128 | 232 → 262 | 27 |
| 17 | 1540 | 2220 | 2680 → 3480 | 236 |

For the p≤11 wheel a cycle starts at phase 278 modulo 385 and uses pulse word (78,204,246,204,372,78,36,372). For p≤7, a 120 self-loop suffices. An exact integer replay for all four thresholds:

~~~js
for (const [ps,H,E0,E1,K] of [
 [[5,7],120,4,8,2], [[5,7,11],372,20,30,5],
 [[5,7,11,13],1128,232,262,27], [[5,7,11,13,17],2220,2680,3480,236]
]) {
 const W=ps.reduce((a,b)=>a*b,1), good=r=>ps.every(p=>r%p!==0);
 const S=Array.from({length:W},(_,i)=>i).filter(r=>[0,1,2,3,4,5].every(i=>good(r-30*i)));
 const index=new Map(S.map((r,i)=>[r,i]));
 function test(cap) {
  const J=S.map(r=>{
   const out=[];
   for(let B=36;B<=cap;B+=42) {
    let t=r;
    if([B,30,B,30,30,30,30,30].every(a=>good(t=(t+a)%W)))out.push(index.get(t));
   }
   return out;
  });
  const ind=Array(S.length).fill(0),lng=ind.slice(),U=[];
  let E=0;
  J.forEach(s=>s.forEach(j=>{if(j===undefined)throw Error('anchor');ind[j]++;E++;}));
  ind.forEach((x,i)=>{if(!x)U.push(i);});
  for(let i=0;i<U.length;i++)for(const j of J[U[i]]) {
   lng[j]=Math.max(lng[j],lng[U[i]]+1);
   if(--ind[j]===0)U.push(j);
  }
  return [E,U.length!==S.length,Math.max(...lng)];
 }
 const a=test(H-1),b=test(H);
 if(a[0]!==E0||a[1]||a[2]!==K||b[0]!==E1||!b[1])throw Error([ps,a,b]);
}
~~~

Three independent handles that survived the archive pass: [bounded-deviation wheel jumps](https://github.com/eliottcassidy2000/math/blob/7adcbaccd491356a5a0b6878f7821e8e2b3f223a/research/hardy-gilbreath-gap-anchor-bounded-deviations-prime-wheel.md) supply the literal ordered representatives, though the new submask argument keeps entire pulses; [the depth-six CRT forcing certificate](https://github.com/eliottcassidy2000/math/blob/42e8c6f1597a2528898eb792d2fdfddb0704e773/research/littlewood-gilbreath-depth-six-wheel-profile-below-210.md) handles skipped offsets after endpoint admissibility; [the finite prime-parity phase/depth/polarity probes](https://github.com/eliottcassidy2000/math/blob/ddd1195552e5eabee73da364762302814b83db00/research/weil-gilbreath-zigzag-noisy-phase-depth-and-polarity-bank.md) similarly keep a phase that a pooled count loses, but recover an observer state rather than certifying prime-gap dynamics. None transfers this result to near-range windows with unconstrained integer deviations or proves a leading-wall implication.
