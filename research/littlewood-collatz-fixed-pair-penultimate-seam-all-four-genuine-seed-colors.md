# The penultimate common-suffix seam has all four colors on genuine fixed-pair seeds

The [seven-bit boundary](https://github.com/eliottcassidy2000/math/blob/10fc99ca7ea99a826966c6b1a74dd09ff8005f16/research/heraclitus-collatz-common-suffix-fixed-rung-dyadic-boundary.md) gives one compatible seven-move refinement of 01011 at landing 3k−2 for each *postulated* value of m mod 32, where the actual seed is 2^(3k)m−5 and m=1 mod 8. None of the four colors is lost when the original pair of fresh square joins is imposed. On **every** k≥7, each of the four refinements occurs as the required dyadic address on infinitely many genuine seeds for the already verified (32,32) pair. Each has limiting fraction exactly **1/4** in the height-bounded count on that rung. This counts seed colors, not actual third square joins.

## A full disk, with the same exponent throughout

Use the [signed Pell clock and genuine-seed census](https://github.com/eliottcassidy2000/math/blob/fc053428c629a7b50f51a8874898badd27157d62/research/collatz-sharp32-pell-join-exact-logarithmic-count.md). Write U=5+2√6 and u_e+v_e√6=(1+√6)U^e, B(e)=(8Jv_e²+K)/P, with J=3^20, K=92064214136 and P=14755320499. The ring formulas make sense modulo powers of 2 even before imposing the odd-prime integrality mark. Both u_e and v_e are odd. For s≥1 and odd w, writing U^(2^s w)=a+b√6 gives v₂(b)=s+1 and v₂(a−1)=2s+2. For w=±1 this follows by squaring from U; the norm identity gives the second valuation from the first. Taking odd positive powers preserves the leading term of b binomially, and conjugation covers negative powers.

Consequently if e'−e=2^s w, then v_e'−v_e=(a−1)v_e+b u_e has valuation s+1. The sum v_e'+v_e has valuation 1, since s≥1. Hence
```
v₂(B(e')−B(e)) = v₂(e'−e)+5       (e'≡e mod 2, e'≠e).
```
In particular an exponent class modulo 2^j with j≥1 fills its entire B disk modulo 2^(j+5): at any additional precision, the exponent refinements give distinct output residues in that disk, and the two finite sets have the same size. The same remains true *on each fixed integrality class modulo P−1*, by CRT, since v₂(P−1)=1. The statement about the 2-adic disk is closure; each finite residue is actually realized by infinitely many integral positive seeds by taking large exponents in its CRT progression. The exact strict meeting check and automatic ternary constraint are inherited from the signed Pell source.

## The color split

On one rung, B=2^(3k)m with m=1 mod 8 is the marked disk B=2^(3k) mod 2^(3k+3). An already-legal exponent class mod 2^(3k−2) therefore has **four** refinements mod 2^(3k), mapping bijectively to m = 1,9,17,25 mod 32. This holds on each of the four odd-prime integral classes individually, so any one seed color selects four exponent classes mod 4T_k out of sixteen, where T_k=7377660249·2^(3k−2) is the uncolored clock. As in the census note, the number of exponents corresponding to seeds ≤X is log X / log U + O(1) in an interval. Hence the count of any single color is
```
log X / (T_k log U) + O(1).
```
The four colors select four distinct seven-move addresses through y = 23−4·3^(2k−1)m mod 128. Multiplication by that odd power of 3 permutes the four possible m digits, so every valid seven-move choice is needed on a full quarter of the genuine seeds. The same ternary or odd-prime tests applied to a potential **third** inverse path can still reject all four choices. The no-go at 3k−1 remains unchanged.

The archive [common suffix mask](https://github.com/eliottcassidy2000/abstract-structures/blob/4f81f2f31a2f82200acdf1d380662eaba16dad12/abstract-concepts/phase-keys-and-common-suffix-masks.md) separates address from verdict; the [many-square stopping rule](https://github.com/eliottcassidy2000/math/blob/467d7aa35c807fe65e29f298c023d682dc820be8/research/ramanujan-collatz-full-dyadic-disk-sharp-many-square-cutoffs.md) explicitly needs a full disk. Here that premise is verified on each marked exponent branch, without pooling unrelated phases.
