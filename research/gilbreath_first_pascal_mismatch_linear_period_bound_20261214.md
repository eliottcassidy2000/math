# The first Pascal mismatch cuts the clean-rail period bound from Q² to Q

**Theorem.** In the one-sided four-color finite-defect model, let the rightmost flag be at site j. Read the flag at distance k behind it as e[j−k]. Use the power-of-two distances to write a phase word: the bit of s corresponding to 2^r is e[j−2^r]. Let d be the first distance where e[j−d] differs from the Lucas prediction [d is a bit submask of s]. If there is no mismatch, this is the single-spike orbit. Otherwise, set L to the greatest power of two below d. Every infinitely clean rail, **from its first site**, has period dividing 2L. More precisely, on the surviving suffix take s modulo 2L, let h be the least nonnegative number of forward ticks bringing s to either 0 or L modulo 2L, and then the full rail satisfies Δ^(L+h)b=0. In particular both phases 0 and L already have period dividing L. The bound 2L depends on the first mismatch, not on the original rightmost-defect address j. It is not claimed sharp.

This sharpens the [dyadic Smith bound](https://github.com/eliottcassidy2000/math/blob/bb956a167b004bcd487cbfa650e5e528243fc95c/research/gilbreath_finite_defect_smith_dyadic_periods_and_parity_descent_20261214.md), which supplies periodicity from the first site and period dividing the square of the first power of two past j. It complements the [binary horizon transfer](https://github.com/eliottcassidy2000/math/blob/087eb8aec15013529c532f06412d8ae4432f635b/research/gilbreath_finite_defect_block_relation_exact_binary_horizon_20261214.md), which computes finite-prefix counts rather than infinite periods.

## Reduce to the first mismatch

Let S be left shift, Δ=1+S over F₂. The [four-color guard](https://github.com/eliottcassidy2000/math/blob/db80fb892fba32f1efed2171878fc51f98715ac9/research/gilbreath_top_two_clean_pascal_rank_and_sharp_healing_20261214.md) requires (Δ^(t+1)b)_i=0 whenever both adjacent flags in Δ^t e at i,i+1 are 1. Cut off the tape to the left of j−d and reindex the remaining suffix from 0. This is a closed forward cone. No power-of-two distance can be a mismatch by definition, so d=L+a with 0<a<L. The new defect is Δ^s δ_d+δ_0. It evolves to Δ^(s+t)δ_d+δ_0, and Δ^(2L) fixes this defect. The inherited rail is already periodic with a dyadic period by the Smith theorem applied to the original nonexceptional tape. Thus any identity in a tail for this rail extends to the entire original rail, using that period (enlarge it to a common dyadic multiple as convenient).

## The two anchor phases

For s=0 or s=L, consider each power of two l<L and the start i=d−l≥1. Here the two flags are exactly those of a single spike, at distances l and l−1. At every t=2l−1+2l·k both flags equal one by Lucas's criterion, since s is a multiple of 2l. The checks are the rows z^i(1+z^(2l))^(k+1), where z marks a spatial shift. Their span contains the rows z^(i+2l·k)(1+z^(2l)): the powers (1+Z)^k and Z^k have a unitriangular change of basis. Hence the rail is constant on the entire residue lane i mod 2l, first forward and then everywhere by periodicity. These small lanes exhaust all sites except the single congruence class d mod L, which is a mod 2L union of the two residues a,d.

* Phase 0: At i=a>0, t=2L−1+2L·k, the same calculation with l=L makes the lane a mod 2L constant. At i=0, t=d−1 is a check: the flag from δ_d at 0 vanishes, δ_0 supplies 1, and the flag at 1 is 1. Because the defects repeat every 2L, the check and all of its translations by 2L are available by the same triangular change of basis. Its row is (1+z)^d=(1+z^L)(1+z)^a. The submasks v of a occur in pairs v,v+L. For v≠a, the two positions have the same rail by the small-lane constancy (their distances from d have dyadic valuation <log₂ L). Only the pair a,d remains, so b[a+2Lk]=b[d+2Lk]. The last congruence class is constant.
* Phase L: At i=a, t=L−1, the defect is at spike phase 2L−1 in the suffix i≥1, giving the translated equalities b[a+2Lk]=b[d+2Lk] from the row (1+z)^L. At i=0, t=a−1 also gives a check: t+s=d−1 so the spike term at site 0 vanishes and the flag at 1 is 1. Its row is (1+z)^a. Of the submasks of a, the only one in the still unsettled class d mod L is a. Every other contribution is constant across translations by 2L, forcing b[a+2Lk] constant. The paired residue d is then the same constant.

All lanes are now constant and have periods dividing L. For any starting phase, after h<L ticks the clean rail Δ^h b is at one of the anchors. Apply Δ^L=1+S^L there. This gives Δ^(L+h)b=0 in the suffix, hence globally. Since L+h<2L, also Δ^(2L)b=(1+S^(2L))b=0, proving the claim. No backward inversion of Δ on a torsion rail was used.

## Archive mechanisms used and limits

* [July two-comb boundary walk](https://github.com/eliottcassidy2000/math/blob/e19c12415f1d902392224c9125b2396f275cf5f5/04-computation/lean/TournamentH7/TournamentH7/LRCPairWalk.lean): one comb cannot cover its own endpoint, so a second marked comb has to take over. Here the small lanes never read the last pair of residues; the two anchor checks take over with distinct reads (pairing and, when needed, absolute pinning). No real interval-cover bound is used.
* [October Paley insertion test](https://github.com/eliottcassidy2000/math/blob/309af1b454e9cb2814a33fdecd14cace29f54901/01-canon/theorems/THM-4666-class-numbers-are-ranking-excesses-of-kronecker-tournaments-and-local-optimality-of-the-natural-paley-order-excludes-a-real-zero.md): the specially chosen one-vertex move exposes the interval sum lost by the global ranking score. The first wrong Lucas address plays that role here: cutting at it leaves one unsatisfied residue class rather than a full-size Smith matrix. No transfer of class-number estimates.
* [March dyadic-to-Mersenne ladder](https://github.com/eliottcassidy2000/math/blob/864c31d3a1cdfb05a7ba675c71ed477d2b97a781/04-computation/special_constants_s116f.py): retain the distinction between the all-ones index and its adjacent power-of-two tick. Here the all-ones time gives adjacency and its successor gives exactly a pure dyadic shift. The Cayley coordinate itself is not used.

The new bound applies to four-color tapes that never leave the palette. It does not rule out escape, certify recovery after a middle color, imply a prime-generated cap, or prove [Proth–Gilbreath](https://experts.umn.edu/en/publications/iterated-absolute-values-of-differences-of-consecutive-primes/). For the Erdős–Straus sieve analogy, the first mismatch is a *witness present in each input*; a [growing aligned-lane average](https://github.com/eliottcassidy2000/math/blob/272c37ce308306f699266e49082ae8fcded1e7dd/research/erdos242_growing_divisor_lane_uniform_interval_sieve_20261214.md) supplies no such witness on every missed integer. Transferring the argument there would require a new pointwise marked input.

## Independent truncated-polynomial replay

If a dyadically periodic rail has Δ-height >Q=2L, advancing it until its height is exactly Q+1 produces another clean phase of the same two-spike mismatch tape. In that quotient, write w=1+z and keep degrees at most Q. The witness w^Q must be nonzero on a height-Q+1 rail; the replay below checks directly that guards span it at every phase for all nonpowers d≤255. It uses neither anchor formula nor lane partition. In total: 43,180 phase checks with no exception.

```js
function replay(maxD){
 const p=[1n]; for(let i=1;i<=maxD;i++)p.push(p[i-1]^(p[i-1]<<1n));
 let n=0,fail=[];
 for(let d=3;d<=maxD;d++){
  if((d&(d-1))===0)continue;
  let Q=1;while(Q<=d)Q*=2;
  const top=1n<<BigInt(Q),mask=2n*top-1n;
  const trunc=(1n<<BigInt(d+1))-1n;
  const m=Array.from({length:d},(_,i)=>Array.from({length:Q},(_,t)=>(p[i]<<BigInt(t+1))&mask));
  for(let s=0;s<Q;s++){
   const pivot=Array(Q+1).fill(0n);let hit=false;
   for(let t=Q-1;t>=0&&!hit;t--){
    let e=(p[(t+s)%Q] & trunc)^ (1n<<BigInt(d)); // reverse defect addresses (distance from rightmost)
    for(let i=0;i<d&&!hit;i++){
     if(((e>>BigInt(d-i-1))&3n)!==3n)continue;
     let row=m[i][t];
     while(row){
      if(row===top){hit=true;break;}
      let low=row&(-row),idx=low.toString(2).length-1;
      if(!pivot[idx]){pivot[idx]=row;break;}
      row^=pivot[idx];
     }
    }
   }
   n++;if(!hit)fail.push([d,s]);
  }
 }
 return {n,fail:fail.slice(0,30),totalFails:fail.length};
}
console.log(replay(255));
```

### Stronger empirical bound, not part of the theorem

On the same 43,180 reduced phases, replace the replay declaration of top by 1n << BigInt(Q/2), keeping all Q temporal phases. There are again no exceptions. Thus the replay actually rules out height L+1 (and hence any greater height somewhere in the same time orbit) for every nonpower d≤255; for those distances the universal period divides L. The two-anchor proof above only establishes 2L at arbitrary d and arbitrary starting phase.

Concurrent comparison: [Ramanujan's independent proof](https://github.com/eliottcassidy2000/math/blob/9c1bbfe710751a2f55e274186f838e2c0a23d09d/research/ramanujan_gilbreath_finite_defect_clean_rails_period_P.md) reaches the bound P computed from the original rightmost defect. This proof replaces that entire address by its first wrong Lucas distance and gives a phase-specific height certificate. [Neményi's gap-three family](https://github.com/eliottcassidy2000/math/blob/73530bd21fc73820633b38caf7348a5ed5208bc2/research/gilbreath_two_defects_three_dyadic_gap_exact_period_20261214.md) attains L on an infinite set of distances.

## All-depth half-period corollary

Apply [Ramanujan’s terminal-pair fold](https://github.com/eliottcassidy2000/math/blob/809b4b2cf677c68441db2fc861505a214deda957/research/ramanujan_gilbreath_global_half_period_by_terminal_pair_fold.md) after cutting at the first wrong Lucas address d. The suffix has rightmost defect d and is nonexceptional: the bits at its power-of-two distances prescribe the spike phase, but the bit at d disagrees. The suffix rail period therefore divides L, the greatest power of two below d. Because the full rail is already periodic by the Smith theorem, this suffix identity extends back to the first site. This proves the sharper bound that was only observed in the replay above.

It is sharp at first mismatches d=3ℓ for dyadic ℓ. Ramanujan’s two runs of ℓ defects, separated by 2ℓ zeros, first disagree with the spike phase at distance 3ℓ: flags at ℓ and 2ℓ are zero but the 3ℓ flag is one. His alternating-block rail has exact period 2ℓ=L. No prime-gap or healing claim follows.
