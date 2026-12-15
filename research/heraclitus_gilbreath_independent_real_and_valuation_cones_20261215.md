# Consecutive primes can decouple real comparisons from every marked valuation order

[Parmenides's opposite cones](https://github.com/eliottcassidy2000/abstract-structures/blob/54b7120694233b19da569e507bc74acfca931a8c/abstract-concepts/gilbreath-actual-prime-same-residues-opposite-comparison-cones.md) change the order of the marked valuations along with the real comparisons. Those orders can instead be prescribed independently, on actual consecutive-prime blocks.

Fix the number m≥2 of half-gaps, a common zero modulus M, a lower bound H for every cell, and any finite bank S of valuation primes. Choose, independently:
- one real orientation, rising or falling;
- for each p∈S a valuation orientation, increasing or decreasing, and any desired class for the cell valuations modulo a prescribed positive integer T_p.

Then infinitely many blocks of m+1 consecutive primes have these properties. The real comparison at **every** adjacent pair in **every** nonterminal half-gap row has the chosen real orientation. All cells exceed H and vanish mod M. At each marked p each row has the chosen strict valuation orientation. The valuation at any cell is that of the leftmost input half-gap in its interval for increasing orientation, or the rightmost one for decreasing orientation. Every valuation lies in the chosen class mod T_p. In particular one can reverse *all* real comparisons while preserving the entire **rank-compressed valuation triangle** at every marked prime: replace each of the original half-gap valuation values by its rank and use the induced ranks for all other cells. The actual numerical valuations need not agree across the two families.

## Separate the archimedean address from the normalized local digits

Use [Banks–Freiberg–Turnage-Butterbaugh, Theorem 1](https://arxiv.org/pdf/1311.7003#page=2), with its required number k of admissible shifts for m+1 consecutive primes. Let g=2M′, where M′ is a multiple of M and every prime ≤k. Each shift will be of the form 1+g times an integer, so admissibility at these small primes is automatic; for primes >k there are fewer than p shifted forms. Also g is coprime to every shift.

For each p choose a sequence s_(p,1),…,s_(p,k) of distinct nonnegative integers strictly monotone in the desired valuation orientation, and all congruent to the desired class minus v_p(M′) modulo T_p. Choose L_p above every s_(p,i). By CRT choose 0≤a_i<C=∏p^L_p with a_i≡p^(s_(p,i)) mod p^L_p. (For the empty bank use C=1.) Choose B>2^(m+4) sufficiently large for H, and take shifts in their natural increasing order
```text
b_i^+ = 1+g(C B^i + a_i),          rising;
b_i^- = 1+g(−C B^(k+1−i) + a_i),  falling.
```
Translate by a common multiple of g if desired. Both sequences are strictly ordered; their archimedean increments have exponentially separated scales. For example for three increasing selected exponents i<j<l in the rising case, the successive gap scales in units gC are B^j−B^i+η and B^l−B^j+η′ with |η|,|η′|<1. The ratio is >B−2, since the numerator is >(B−1)B^j−1 and the denominator is <B^j+1. In the falling case reverse the input row to get that same estimate. The theorem selects a fixed subtuple and infinitely many translates which are actual consecutive-prime blocks. Both orientations can be covered by one finite span bound depending on the parameters, not on the translate.

On an increasing geometric-ratio row the last term dominates every signed forward difference: the sum of all earlier terms of a row-r stencil in absolute value is at most (2^r−1)/(B−2) times the last height. This includes the next difference, so it certifies every comparison. The absolute rows are therefore the forward-difference rows. Reversal gives the conclusions for decreasing gaps. Taking B sufficiently large makes the original gaps, and therefore all cells, exceed H.

At a marked p the archimedean part of each shift multiple is divisible by p^L_p. For selected indices i<j the local half-gap valuation is v_p(M′)+min(s_(p,i),s_(p,j)), because the two exponents differ. These valuations increase or decrease according to the chosen local orientation, independently of the sign used for the archimedean term. In every descendant stencil the extremal input valuation is unique and its endpoint coefficient is ±1. Thus that valuation survives unchanged in the absolute-difference cell and the endpoint rule follows. This also proves the constancy of the valuation congruence class and the exact rank-compressed diagram.

## The angular mark that repairs this particular loss

If adjacent positive cells A,B have different p-valuations and C=|B−A|, let U be the one of A,B with lower valuation. Divide C and U by their common power of p. Then the ratio of their resulting unit residues is +1 when U is the physically larger input, and −1 when it is the physically smaller input. One field digit suffices at odd p; at p=2 use two unit digits, because the signs coincide mod 2 but not mod 4. That is a marked, joint comparison of the two units on the actual pair, not another valuation or an absolute height bound. It resolves every local comparison in the constructed family when S contains such a prime. The mechanism is the same separation between valuation and divided map seen in the [ramified scalar seam](https://github.com/eliottcassidy2000/absolute-shtuka/blob/964845d72278383c79a0e30cadd164f06999a0f8/notes/ramified-scalar-seam-smith-budget-20261215.md), but this is only an arithmetic test, not an identification of that seam with prime gaps.

The construction is local on prime blocks; it neither places these patterns at the wall from 2 nor supplies any quantitative upper bound for where they occur. It does not rule out using full exact valuations: the proved ambiguity is for residues of the integers, ranks and prescribed congruence classes of valuations, not for all their numerical values.
