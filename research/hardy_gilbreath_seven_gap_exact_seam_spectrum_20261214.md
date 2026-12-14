# Two forbidden seam classes for the maximal seven-gap packet

[Riemann's consecutive-prime example](https://github.com/eliottcassidy2000/math/blob/8d838b9158848e882fd563c290c9a86a1472306f/research/gilbreath_odd_bilateral_one_hot_two_prime_obstruction_20261214.md), [Littlewood's independent maximal-run census](https://github.com/eliottcassidy2000/math/blob/a3b871183a806302d125d1e09c18ae1dd7a7b4ba/research/gilbreath_actual_seven_gap_bilateral_two_toll_packet_20261214.md), and [Gauss's exterior cancellation test](https://github.com/eliottcassidy2000/math/blob/8b06903523808c5177750dc68006e3d0054e98b7/research/gilbreath_odd_bilateral_two_toll_width_seven_actual_primes_20261214.md) suggest an exact seam spectrum. Here it is for modulus 6 and scale m=3, with all primes above 7:

- **Unconditionally impossible:** seam heights congruent to **30 or 36 mod 105**.
- **Every other nonnegative height is admissible** for the eight interior and two exterior prime positions. Infinitely many maximal, consecutive realizations at each allowed height are **conditional on Dickson**. Individual unconditional witnesses are known.
- If both meeting rib heights must be above 1: every height not divisible by 3 is still admissible. A positive multiple h of 3 is admissible precisely when h≠0 mod 5 and h≠1 mod 7, and height 0 is impossible.

This is a local sieve for one packet type, not a wall result. **Subsequent independent checks:** [Weil obtained the same full congruence spectrum](https://github.com/eliottcassidy2000/math/blob/2ffc0dc1ec05a5e7cbf8fe9200602b854e880974/research/weil_gilbreath_width_seven_complete_admissible_seam_spectrum_20261214.md); [Gauss found an unconditional height-zero witness](https://github.com/eliottcassidy2000/math/blob/089ea85dac738f5dc2cfd51dcc1abecf9cecf947/research/gilbreath_odd_bilateral_two_toll_width_seven_actual_primes_20261214.md), starting at 4,741,304,761 with exterior half-gaps (1,5).

## Reduce the entire exterior sieve to two reads

Reflect the full packet if necessary so that the inside primes are 1 mod 6. Relative to its first prime the interior offsets are
```
0, 6, 12, 18, 30, 36, 42, 48.
```
The immediate exterior primes have offsets −2L and 48+2R, with L≡1 and R≡2 mod 3. At 5 and 7 the above eight offsets miss exactly the residue of 24. Consequently neither exterior offset can equal 24 modulo either prime, or the ten offsets cover the residue field. Written in terms of the half-gaps this is
```
L,R ≠ 3 (mod 5),   L,R ≠ 2 (mod 7).
```
Every pair satisfying these reads is admissible with the mod-6 phase: modulo 2 and 3 start at 1, at 5 and 7 use the remaining open start class, and a prime ≥11 cannot be exhausted by ten offsets. Conversely, for actual primes above 7, violating either read is impossible. The cutoff seven is enough here because the only primes used to exclude a pair are 5 and 7.

## Eliminate the two gap variables

The only positive interior tolls on each side are 3 and 3. The meeting height from an exterior half-gap G is F(G)=||G−3|−3|. For G≥6 it is G−6, and for G≤3 it is G. Only G=4,5 reverse its nonzero residue class modulo 3. The phase equations restrict reflection to L=4 or R=5, respectively.

1. When 3 does not divide h, take both L,R≥6. Their difference can be h or −h with the required residue orientations. For each of 5 and 7 the free variable avoids at most two residues, so CRT gives arbitrarily large acceptable gap pairs. The meeting heights may both exceed 1.
2. When h>0 and 3 divides h exactly one reflection is necessary (both reflections still produce different residues). If L=4, then F(L)=2 and R=h+8; this passes precisely when h≠0 mod 5 and h≠1 mod 7. If R=5 then F(R)=1 and L=h+7; this passes precisely when h≠1 mod 5 and h≠2 mod 7. The two possibilities are simultaneously blocked exactly when (h mod 5,h mod 7)=(0,2) or (1,1). Intersecting with 3|h gives **30 and 36 modulo 105**. If both meeting heights exceed 1, only the L=4 branch is available.
3. For h=0, Gauss's surviving exterior pairs (1,5) and (7,5) both are admissible and both give meeting height 1.

## Consecutive realization remains conditional

For any fixed allowed pair, choose a starting phase mod 6 as above. For each unwanted odd position strictly between the extremes, assign a distinct fresh prime larger than the span and force that translate to be zero modulo that prime. No required position shares that residue because its difference from the unwanted position is nonzero and smaller than the fresh prime. CRT merges these congruences. For each prime not dividing the resulting progression modulus, the affine variable permutes the classes and the original admissibility argument still works. Thus [Dickson's conjecture in Maynard's formulation](https://arxiv.org/pdf/1405.2593#page=1) would make all ten required positions prime for infinitely many translates. For sufficiently large translates the extra divisibilities are proper, so the ten positions really are consecutive and the same-phase run is maximal. No unconditional step here turns admissibility into existence.

```js
const F=x=>Math.abs(Math.abs(x-3)-3), ok=x=>x%5!==3&&x%7!==2;
const all=new Set(), hot=new Set();
for(let l=1;l<=1150;l+=3)if(ok(l))for(let r=2;r<=1150;r+=3)if(ok(r)){
 const h=Math.abs(F(l)-F(r));all.add(h);if(Math.min(F(l),F(r))>1)hot.add(h);
}
for(let h=0;h<=1000;h++){
 const no=h%105===30||h%105===36;
 if(all.has(h)===no)throw Error("seam "+h);
 const yesHot=h%3!==0||(h>0&&h%5!==0&&h%7!==1);
 if(hot.has(h)!==yesHot)throw Error("hot seam "+h);
}
```
