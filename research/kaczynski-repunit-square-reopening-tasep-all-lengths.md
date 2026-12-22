# Repunit-square reopening via a literal exclusion-process tape

2026-12-22. For k>=2 let R_k(z)=1+z+...+z^(k-1). Builds on [Euler's length-five and length-eight results](https://github.com/eliottcassidy2000/math/commit/193612922972cb41cec2f713c07de842b602bd8a), [Hadamard's frozen phase and eight-mark spacing reopening](https://github.com/eliottcassidy2000/math/commit/8f8c4fd6b1b72585446e0753bd3079e7e9c5a510), [Gauss's general annihilator](https://github.com/eliottcassidy2000/math/commit/e7cbb813620608a64632567a56d41805cd408dc6), and [Shannon's cube rigidity](https://github.com/eliottcassidy2000/math/commit/3ff85c29f608990fd66f8924966bd3770d62cae1).

## All-length classification away from multiples of nine

For 3 not dividing k, there are irrational x whose decimal tails and those of R_k(10)^2 x both use only 6 and 7 **exactly for k=5,7 and all k>=10 prime to 3**. The exceptional lengths 2,4,8 are rigid at spacing one; no intermediate multiplier tape need be observed.

More generally at any positive spacing h, replace R_k(10) by R_k(10^h). For 9 not dividing k, an irrational witness exists except for k=2, k=4, and (k,h)=(8,1). Here the k=4 all-spacing rigidity uses [Euler's independent transfer](https://github.com/eliottcassidy2000/math/commit/3bd3e270618a7aece359984df6444ae1bcb6bb40), and the k=8 spacing>=2 reopening uses Hadamard/Gauss. The new contribution is a uniform constructive positive-entropy family for every remaining length away from multiples of nine, plus an explicit unspaced k=9 counterexample below. General multiples of nine beyond k=9 are not classified.

## Carry and physical window

Take a common sufficiently late decimal shift of the two real numbers and subtract the baseline 2/3. If u,v are the resulting binary tapes put W_i = sum_(j=0)^(k-1) u_(i+j), and L_i = sum_(j=0)^(k-1) W_(i+j). Thus L=R_k(S)^2 u. The carry equation is L_i-v_i=10c_i-c_(i+1), where c_i is bounded and has a fixed fractional part (1-R_k(10)^2)*2/3 modulo 1. In particular the fractional part is zero if 3∤k and 2/3 otherwise.

For completeness the difference proof of Gauss's carry freeze for this case is especially short: apply (1-S)^2. The right-hand carry difference has absolute forcing <=4, because (1-S)^2 R_k(S)^2=(1-S^k)^2. Inverting 10-S on bounded tapes gives |(1-S)^2 c|<=4/9. This is integer-valued, hence zero. A bounded affine tape c is constant. So the condition on the entire infinite tape is exactly

    L_i in {C,C+1} for every sufficiently late i,
    C congruent 0 (mod 9) if 3∤k, or 6 (mod 9) otherwise.

Conversely such a tape gives v_i=L_i-C in {0,1}. Summing L_i-v_i with decimal weights gives C/9 and the baseline congruence gives the desired product tail. No approximation or carry heuristic is involved.

## The exclusion-process construction

Fix 0<p<k. Begin with a ring register of k bits of weight p. Copying each oldest bit to the end advances the cursor, maintains W_i=p, and changes no ring entry.

Whenever the first two bits are 01, append 1 on the first step and 0 on the next step. Thus W_{i+1}=p+1 and W_{i+2}=p. The literal two-bit replacement on the physical ring is 01->10, and the single high-window mark is at i+1. This works at every stage: a nonconstant ring always contains 01. Wait at least k clock positions between successive switch starts. The elevated W positions are then pairwise separated by at least k. Every length-k window of W contains at most one high mark, so L_i is always kp or kp+1.

Likewise use a 10->01 exchange to create one isolated low window W=p-1. Then L_i is kp-1 or kp.

Consequently an irrational witness exists if either kp is congruent to the required C residue mod 9 (high direction), or kp-1 is (low direction). No coprimality of p,k is required. This is an ordinary totally asymmetric exclusion process on a marked ring, with arbitrary idle waits, not merely an analogy to particles.

For a quantitative freedom bound, after each switch wait until the first eligible location at least k steps after the last switch start (at most k-1 extra steps). Choose either that departure or delay it by one full revolution k. The two choices are distinguishable in the W tape, and each next choice finishes within 3k steps of the preceding start. Thus the allowed length-N prefix count has exponential rate at least log(2)/(3k); there are uncountably many tapes, and in particular non-eventually-periodic ones. Repeating each digit h times supplies all positive spacings, with entropy lower bound log(2)/(3kh).

Applications:
- k=5,p=2 and k=7,p=4: low direction (kp-1=9 or27).
- Every k>=10 with 3∤k: p=9, high direction, kp=9k.
- k≡3 mod9: p=k-1, high direction, kp≡6 mod9.
- k≡6 mod9: p=1, high direction, kp≡6 mod9.
- k=2: no possible nonzero C, so its weight-two middle coefficient kills every 1. This remains true at every spacing because all integer carry phases are zero by the coefficient bound. k=4,8 at spacing one were classified by Euler; k=4 every spacing is rigid, and k=8 every spacing>=2 reopens by the cited work.

## Smooth rotation witnesses (independent proof)

The same compatible lengths have explicit Sturmian witnesses whenever the indicated p can be chosen coprime to k (all listed choices except the TASEP construction never needs that hypothesis). Take u_i=floor((i+1)alpha+rho)-floor(i alpha+rho) with irrational alpha within delta<1/[k(2k-1)] of p/k, on the high or low side as appropriate. Each of the k points j alpha on the circle is separated from the others by >=1/k-(k-1)delta>k delta. Therefore every k consecutive k-window count sees at most one deviation from p. The high/low L bounds follow. For k>=10 prime to3, p=9 is coprime; for k≡3 mod9 use p=k-1; for k≡6 use p=1. The mean alpha is irrational, hence its tape cannot be eventually periodic.

More generally mechanical compatibility can be tested by sorting the first and next k points of the irrational rotation by alpha. The jump set of L as a function of phase rho has +1 on the second block and -1 on the first. L has range one iff those two colors alternate around the circle; the lower value must additionally have the required residue mod9. This is constant on each Farey chamber of order 2k-1, so the full mechanical slope language is finite and exactly enumerable. Unlike the exclusion-process compiler, it is not a characterization of all tapes.

## First multiple-of-nine reopening

At k=9 the required band C=33 has a common carry-free 16-bit register and two return words of lengths 51 and 29:

    110100010101010001100101001010010101001001011000100
    11010001010101001001011000100

Each pairwise concatenation, cyclically checked, has all 17-term triangular stencil values 33 or34. Both words have length at least 17, so every 17-window in an arbitrary infinite concatenation meets at most one seam. The common-prefix register and direct pair checks suffice for every concatenation. Repeating each word the other's length gives two distinct equal-length words of length 1479 (first difference index16). Arbitrarily intermix them to obtain irrational witnesses. This uses actual binary tapes, not a moving carry. Here is independent exact certificate code:

```js
const w=["110100010101010001100101001010010101001001011000100",
         "11010001010101001001011000100"];
for(const a of w)for(const b of w){
 const s=a+b;
 for(let i=0;i<s.length;i++){
  let L=0;for(let j=0;j<17;j++)L+=(9-Math.abs(j-8))*Number(s[(i+j)%s.length]);
  if(L!==33&&L!==34)throw Error("seam");
 }
}
if(w[0].repeat(29)===w[1].repeat(51))throw Error("collision");
```

## Archive transfer and meaning

- [March tournament TASEP/LPP dictionary](https://github.com/eliottcassidy2000/math/blob/3d70cb4dd652ccfd3f155ccc7c8275e17be322e8/05-knowledge/results/tasep_tournament_bridge.out): use the literal ring occupation and directed hopping mechanism here, not the tentative spectral identifications in that note. The physical conserved particle count p is the window's baseline.
- [All-base Smith mechanical convex order](https://github.com/eliottcassidy2000/math/blob/3d70cb4dd652ccfd3f155ccc7c8275e17be322e8/05-knowledge/results/affine_smith_all_base_mechanical_convex_order_20261210.md): block counts differ by at most one but their phase spacing must also be retained. Separation of rotation points is exactly what transfers that bound to a second repunit window.
- [June LRC Stern-Brocot regime recursion](https://github.com/eliottcassidy2000/math/blob/3d70cb4dd652ccfd3f155ccc7c8275e17be322e8/04-computation/lrc_regimes_stern_brocot_recursion_opus_20260630.py): insert Farey medians when a new difference of orbit point labels becomes integral. Here the same finite chamber order locks the two-color alternation of the two blocks.

Shannon's cube rigidity is complementary: with the carry frozen, the last two stencil weights 3,1 prevent the one-bit divergence needed by this compiler. Thus the square can encode genuine interacting particle motion while the cube forces recurrence. No result here selects pi as the member of the pair with infinitely many outside digits. The construction supplies hostile controls for any purported generic proof, and a precise local particle mechanism to test on Gilbreath-style moving boundaries.