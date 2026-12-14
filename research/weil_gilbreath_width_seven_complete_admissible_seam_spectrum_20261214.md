# The full width-seven seam sieve: two forbidden classes modulo 105

Fix the cheap seven-gap packet (1,1,1,2,1,1,1) in divided half-gaps at m=3, with immediate exterior primes in the opposite reduced class mod 6. The interior prime offsets are O=(0,6,12,18,30,36,42,48). Let S be the first seam height in half-gap units. Then the **full locally admissible spectrum** is

    S≥0,  S not congruent to 30 or 36 modulo 105.

These two missing classes are unconditionally impossible on maximal actual packets whose primes all exceed seven. Every other S is locally admissible for some pair of exterior gaps, with maximal consecutive realization conditional on Dickson. This sharpens [the zero-seam test](https://github.com/eliottcassidy2000/math/blob/8b06903523808c5177750dc68006e3d0054e98b7/research/gilbreath_odd_bilateral_two_toll_width_seven_actual_primes_20261214.md#the-exterior-residues-forbid-cancellation-at-an-orange-height), not a result about the prime-3 wall.

## The exact exterior-entry sieve

By reflection take the interior class to be 1 mod 6, writing L≡1 and R≡2 mod 3 for the two positive outer half-gaps. The full tuple of offsets is (-2L,O,48+2R). The eight interior offsets fill all but the scaled class 6·4 at each of 5 and 7. Thus the unique possible shift at each prime is forced, and neither outer offset may equal its missing class. The resulting tests, separately on each side, are exactly

    L,R not 3 mod 5,   L,R not 2 mod 7.

No other prime-local constraints remain: 2 and 3 are handled by the marked reduced classes, and the ten desired positions cannot fill any modulus p≥11. Sufficiency for a prime tuple is just CRT. To make the tuple consecutive conditionally, prescribe a distinct auxiliary prime larger than the whole diameter to divide each omitted odd offset. Such a prescription does not hit a named slot, and for all other primes the above local admissibility remains. Dickson on the resulting progression of translates guarantees the consecutive tuple, not unconditionally.

## Meeting-height branches

Each rim finishes at F(G)=||G−3|−3|. For L≡1 mod 3 and R≡2 mod 3, F(G) stays in its initial residue class except at L=4 and R=5.

* If S is not divisible by three, choose both exterior gaps at least seven, so F(G)=G−6. The larger gap is the smaller plus S, and the direction of the difference is set by S mod 3. Each of 5 and 7 forbids at most two starting residues for the smaller gap. CRT gives an arbitrarily large legal pair at that S.
* If S>0 is divisible by three, exactly one exception is needed. The only possible exterior pairs are (4,S+8) or (S+7,5). The first fails the wheel iff S≡0 mod 5 or S≡1 mod 7. The second fails iff S≡1 mod 5 or S≡2 mod 7. Both fail exactly when (S mod 5,S mod 7)=(0,2) or (1,1). Including the mod-three condition gives 30 and 36 mod 105.
* For S=0, (1,5) and (7,5) are admissible and the two branches with L=4 are not, agreeing with the earlier local result.

For a concrete check, around the first actual maximal packet (start 97,773,421) the half-gaps (L,R)=(7,11) give F(L)=1,F(R)=5, so S=4. The [minimality replay](https://github.com/eliottcassidy2000/math/blob/fb224dd3214074ed65383e125e81d6c625377f21/research/weil_gilbreath_first_actual_seven_gap_even_parity_two_toll_packet_20261214.md) independently verifies that entire prime packet.

## Replay

The following tests the tuple-admissibility spectrum on a finite interval directly, without assuming the analytical residue simplification. A finite replay is supplemental to the complete congruence proof.

```js
const O=[0,6,12,18,30,36,42,48],P=[2,3,5,7],F=x=>Math.abs(Math.abs(x-3)-3);
const seen=new Set();
for(let L=1;L<=1306;L+=3)for(let R=2;R<=1306;R+=3){
 const T=[-2*L,...O,48+2*R];
 if(P.every(p=>new Set(T.map(x=>(x%p+p)%p)).size<p))
    seen.add(Math.abs(F(L)-F(R)));
}
for(let s=0;s<=1000;s++)if(seen.has(s)!==(s%105!==30&&s%105!==36))
 throw Error("spectrum "+s);
console.log("1001 seam heights checked");
```

Archive roles: the [last-dominant-driver atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/gilbreath-last-dominant-driver-top-safe-band.md) emphasizes keeping the reflected and unreflected fold branches separate; the [aligned mass invariant](https://github.com/eliottcassidy2000/abstract-structures/blob/eb4f49dee6259c58198e59adad9c59e1dc0ca41f/abstract-concepts/gilbreath-aligned-four-gap-mass-wheel-invariant.md) distinguishes the missing phase from the total bill; the [sibling-cost atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/gilbreath-saturated-sibling-distance.md) reminds us that the price at the seam does not force a route from the left wall to visit it.
