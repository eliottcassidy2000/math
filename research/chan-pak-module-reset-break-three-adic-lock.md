# A neutral vertex breaks the three-adic lock of the nine-digit reset

Combine [the module-valued anchor-chain bank](https://github.com/eliottcassidy2000/math/blob/869de5e88cd579bbdbe2e74fb88ab31ddef08cc4/research/gauss-chan-pak-companion-bands-and-module-valued-rung.md) and [the integral reset analysis](https://github.com/eliottcassidy2000/math/blob/a80a941f795120f978025ba899ea4d4698ed4aff/research/shannon-chan-pak-anchor-chain-complete-reset-smith-four-phase.md). The nine modules have h_i=2397+2i and f_i=38448+4i, 0≤i≤8. After thirteen empty gaps followed by a module, the state becomes
```
(A,P) = (47h_i,56f_i) R,    R=47A_old+56P_old.
```
Thus its returning scalar multiplier is M_i=2209h_i+3136f_i. These nine multipliers have gcd **3**: their base and step are 125867901 and 16962. Consequently every unpadded digit, not just some unlucky digits, pays at least one factor of three into the transmitted state.

Adjoin a universal sink to the *gap module*, not to the whole tournament. Its Hamilton count is unchanged, while every ordered two-slot path cover has two choices for the terminal sink, giving f↦2f. The signed effect at the transmitted state is asymmetric:
```
M_i' = 246440829 + 29506 i,    gcd(base,step)=1.
```
In particular i=1 gives M'=246470335≡1 mod3 (i=2 gives 2), and for that digit the final Hamilton read factor 47h_i+112f_i also is nonzero modulo3. Starting with (A,P)=(1,0), arbitrarily long repetitions of padded digit i=1 keep every resulting Hamilton count prime to three. The modules and closures are physical by the cited anchor-chain construction.

More generally t neutral module sinks replace f by 2^t f. Since (h_i,f_i)≡(2i,i) mod3, the returning multiplier and the final Hamilton-read factor are both zero for every i when t is even, but for odd t they are nonzero exactly when 3∤i. The same parity switch occurs at every depth; it is not inferred from a bounded numerical sample. This removes the forced divisor, not the spacing obstacle: the multipliers remain far apart and no prime representation or Chan–Pak coverage claim follows.
