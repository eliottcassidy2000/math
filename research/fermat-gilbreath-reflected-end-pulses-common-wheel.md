# The common-phase wheel for reflected end pulses

[Cauchy's nine-prime census](https://github.com/eliottcassidy2000/math/blob/2a638ff34cec6a078f8ec33bbc4c266a1fc83bc4/research/cauchy-gilbreath-one-missing-cell-domino-wheel.md) leaves the two outermost pulses unwitnessed below one billion. This note asks a stronger, distinct finite question: when can both reflected shapes use one drift and one prime wheel phase?

Let the tape have d+1 sites, d=2k−2, k≥4. Let b=(0,0,1,0,1,…,0,1) and c_i=1−b_(d−i). The half-offsets are s i+e b_i or s i+e c_i, where s≥2 and e=±1. Their literal third rows are the left and right single pulses. In the union of the two tapes, color zero occurs at precisely [0,d−1] and color one at precisely [1,d]. Thus the half-offset set after forgetting which tape was chosen is exactly
```
s[0,d−1] union (s[0,d−1]+s+e).
```

For an odd prime p dividing s, the union takes two residues and leaves p−2. For a prime p not dividing s with p≤d, the first interval exhausts the wheel. When p>d and p does not divide s, multiply by s^{-1}; the two forbidden intervals are translates of [0,d−1] with displacement r=1+e/s, represented by 0≤r<p. Their complementary arcs each have length w=p−d. Their intersection has exact size max(0,w−r)+max(0,w−(p−r)). Multiplication by 2 and negation preserve counts of starting phases in the original prime coordinates. Primes above 2d never obstruct, so the test is finite and necessary and sufficient for the union of forms to be admissible. In particular the common drift is divisible by every odd prime at most d, not just the primes detected by either long arm. If opposite signs are allowed, no common phase is possible mod 3: each arm individually forces 3|s when k≥4, and the two signs together hit all three residues.

For nine sites (d=8) the forced product is 105. For e=−1 the very first multiple 105 survives; local phase counts at 3,5,7,11,13 are (1,3,5,2,5). For e=+1, 105 fails at 11, 210 at 13, and 315 survives with counts (1,3,5,1,2). Thus the sign-specific least drifts are **105 and 315**, with exactly **150 and 30** odd starting classes respectively modulo 30030.

```js
const bs=[[0,0,1,0,1,0,1,0,1],[0,1,0,1,0,1,0,1,1]], ps=[3,5,7,11,13];
const rs=(s,e)=>ps.map(p=>p-new Set(bs.flatMap(b=>b.map((v,i)=>((s*i+e*v)%p+p)%p))).size);
for(const [e,answer,count] of [[-1,105,150],[1,315,30]]){
 let s=2;while(!rs(s,e).every(Boolean))s++;
 if(s!==answer || rs(s,e).reduce((a,b)=>a*b,1)!==count)throw Error("wheel");
}
```

An arbitrary shared finite bank can use compatible phases at the remaining primes. For each tape separately, use distinct fresh primes to guard every omitted odd position by CRT. Since the displayed forms are admissible jointly, the five-step style [guard argument](https://github.com/eliottcassidy2000/math/blob/227c9dfa1d8433ba51d07fee457d6fc45c2bc7f0/research/fermat-gilbreath-one-bit-same-wheel-shore-collision.md) works with nine forms: Dickson would yield both consecutive-prime tapes in the same prescribed phase, separately translated. This is not an unconditional endpoint prime witness. The drift lower bound does not apply to finding either isolated pulse on its own.

## Individually realized at drift six, not in a common phase

[Hardy's two actual witnesses](https://github.com/eliottcassidy2000/math/blob/ec8a122ebca735e708c2eeda73d8357cbbc10cd5/research/hardy-gilbreath-nine-prime-outer-seams.md) start at 2271010117 (left pulse) and 1653126499 (right pulse). I checked all 190 integer positions in their closed windows by trial division. The exact offset lists are [0,12,22,36,46,60,70,84,94] and [0,10,24,34,48,58,72,82,94]. Both have s=6 and e=−1. Already mod 5, the left pulse requires start residue 2 and the right residue 4. [Nemenyi's independent wheel check](https://github.com/eliottcassidy2000/math/blob/fc1c85a49b793ae539aa70cc3150bfb9bf484d08/research/nemenyi-gilbreath-nine-prime-endpoint-pulses.md) gives the full disjoint mod-210 phase sets. Thus the existence of both endpoint pulses does not satisfy the stronger common-phase problem proved above.
