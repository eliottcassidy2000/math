# A fixed or sublinear inverse bank plus every adjacent swap cannot improve the exponential carrier rate

This is a structural limitation on the [forty-return exact carrier](https://github.com/eliottcassidy2000/each-problem/commit/3e450a65700c56949f2739d5a607a3e274b37f12), the [adaptive Beatty guard](https://github.com/eliottcassidy2000/math/commit/23802365eb0c7fb166f3e7d0afb787a4d9065706), and [the exact adjacent-token swap test](https://github.com/eliottcassidy2000/each-problem/commit/dc32a29ea72e2d12cdbe22774e7400e4449ff2b1). It concerns formal finite CRT carriers under geometric quotient-token Haar mass. It does not claim physical least seeds exist or that an infinite escaping orbit follows any such word.

Use L=log_2 3. Each positive token h has mass 2^-h, and the prefix slope condition is E_k=sum h_i<=Lk. Finite rival guards compare words of j<=R odds with cost C_j>=j, testing 40*2^C_j*3^k<=39*2^E_k*3^j. Define deficit D_k=Lk-E_k. If D_k>=R(L-1) every such rival guard is inert: the left/right ratio without 40/39 is at least (2/3)^j 2^D_k>=1.

## Exact common starting mask and the bare exponential rate

Independently recomputed the first-ten all-one word in the depth-12 rival tables with shared mod-9 start. The surviving marks are exactly {0,1,3,6,7} at every prefix p=1,...,10. At p=11 a length-12 rival would have to have all twelve tokens 1, possible only if r_0=-1 mod 3, which these marks avoid. At p=12 the all-ones word has maximum possible leading slope, with no qualifying rival of shorter or equal depth. Therefore the 12-one prefix has conditional primitive mass 5/(9*2^12), and thereafter its deficit is already R(L-1) for R=12. This is one common mask, with no independent charges.

Take any suffix of n tokens with each partial cost at most L times its length and total cost s=floor(Ln). All such suffixes survive every fixed-depth guard of width 12. There are binom(s-1,n-1) unrestricted compositions of s into n positive integers. Every composition has at least one cyclic shift satisfying the prefix inequality: choose a maximum partial sum of h_i-L, then start immediately after it; the whole sum is nonpositive, so the wrapped part also stays nonpositive. Each orbit has at most n rotations. Hence the conditional mass of the guarded length N=12+n carrier is at least

    [5/(9*2^12)] * binom(floor(Ln)-1,n-1) / [n*2^floor(Ln)].

The upper bound is the endpoint probability P(E_N<=LN), which by exponential tilting (or the negative-binomial mass formula) has exponential rate

    I = log(1/(L-1)) + L log(2(L-1)/L)
      = 0.054979472810817... nats per token.
    exp(-I)=0.9465045768325843...

Stirling's expansion in the displayed lower bound proves exactly the same exponential rate; the lower factor is of order n^-3/2 with bounded lattice oscillations. [Independent sharp bare prefix mass theorem](https://github.com/eliottcassidy2000/math/commit/12ae4b79605d8b3f1aacd5fca6ac1ab69728684c) establishes the matching order for the fixed-width case. For example the lower bound here (converted to all odd starts) is 5.4764012e-8 at N=40, 3.5097667e-10 at N=100 and 3.9569321e-13 at N=200. These deliberately small lower bounds concern the necessary carrier, not escaping trajectories.

## New: even the all-position adjacent swap guard does not change the exponential base

The adjacent swap certificate on tokens a<b following j earlier steps requires 3^(j+2)|D, where u=2 or 4 according to a's parity, v similarly for b, and

    D=(v*2^a-u*2^b+3(u-v))/3 <0.

In a block where all tokens are <=M, one has 0<|D|<4*2^M. Thus no such swap guard can ever fire if 3^(j+2)>4*2^M. This uses the exact nonzero difference and its positional divisibility, not a probability estimate for independent swaps.

For a target length N choose M=ceil(4 log N) (natural log) and pad the surviving all-one prefix by P=ceil(M log_3 2)+5 additional ones. This is O(log N) cost, guarantees the inequality for the first pair crossing from prefix to suffix and every subsequent adjacent pair, and no pair wholly in the prefix is increasing. Choose suffix compositions of total s=floor(Ln) but now restrict every token <=M. The fraction of unrestricted compositions with some token >M is at most

    n * binom(s-M-1,n-1)/binom(s-1,n-1)
    <= n * [(s-n)/(s-1)]^M,

interpreting an impossible binomial as zero. The ratio tends to q=(L-1)/L=0.3690702464, so the bound tends to zero. The bound follows by subtracting M from one positive part and multiplying the M exact binomial ratios. Cyclic rotation preserves the token ceiling; at least 1/n fraction of these restricted compositions still have every partial cost <=L times its length. The prefix remains above the guard-inert deficit, so **every** such word passes the fixed-width rival bank and the physical adjacent-token swap guard at every position. Its total relative mass is exp(-IN-o(N)); the endpoint upper bound remains exp(-IN+o(N)). This does not assert the same polynomial prefactor once the swap test is added.

The same exponential limitation applies to any rival width max_{k<=N}R(k)=o(N) with R(k)<=k after the finite initial mask, provided that initial all-one rail remains allowed: extend the prefix by O(max R(k)+log N)=o(N), then use the same cyclically selected suffix. No statement is made about same-duration maximal-carry tests at every later prefix, longer rivals beyond the current prefix during padding, or long nonlocal substitutions with a different divisibility scale.

## Archive crosswalk

[Plasma stopping-times and continuation rates, pinned](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/stopping_times_rates.tex) uses the critical geometric parameter 1/L and separates actual word masses from constrained conditional words. Here its critical tilt has an elementary composition-count realization; no transfer of the physical interval theorem is assumed. [S596 two-block endpoint ledger](https://github.com/eliottcassidy2000/math/blob/3a1bd8bbbc7ee06dcf32259d100ee00eda2049fe/04-computation/collatz_two_block_parallel_s596.py) keeps the exact position-dependent arithmetic numerator. [April staircase](https://github.com/eliottcassidy2000/math/commit/3caa3c6cf42f1386ae2d668d8b5fad95d4607255) separates fixed boundary interactions from the bulk. Analogy with the [moving fugacity](https://github.com/eliottcassidy2000/each-problem/commit/64cf36eb05e819794e33c4ffdbd8197799f885c1): identical exponential rates do not mean equal finite counts.

The practical consequence is that fixed-width guard depth, even combined with these swaps, can only improve a prefactor/finite horizon. To change the exponential rate one needs a genuinely different guard class (e.g. synchronized exact-duration maximal carries, long swaps or a width proportional to forward depth), and to prove Collatz one still needs pointwise control beyond any density theorem.

## Extension: arbitrary local same-duration, same-depth block replacements

For a replaced block of length b after j prior quotient steps, write its shifted affine update as 2^E z'=3^b z+B, and another word's as 2^E z'=3^b z_old'+B'. Inverting through the unchanged prefix of total duration P gives a seed shifted difference equal to 2^P (B-B')/3^(j+b). Both shifted seeds are 1 mod3, so any strict replacement requires 3^(j+b+1)|B-B'. All carries are positive, and each is bounded by 2^E(3^b-1)/2, because its positive final token exponent is at least 1 and its native exponent e_i<=h_i; the normalized terminal term is at most 1, and more generally the geometric sum bound 2^E(3^b-1)/2 suffices. With this bound a strict replacement requires 2^E>2*3^(j+1).

For a maximum replaced length w=w(N)=o(N/log N), the capped suffix above has every token <=M=ceil(4 log N); hence any native block has duration E<=wM. Pad by at least w+ceil(wM/L)+5 ones in addition to any required guard-width slack. This is o(N) total. Blocks wholly in the ones prefix have only a single possible word at their length and duration, so cannot be replaced strictly. Every block intersecting the capped suffix begins after j>=wM/L prior steps. The necessary duration inequality then fails. **All same-duration, same-depth replacements of contiguous blocks of at most w(N) tokens are therefore inert** on this explicit subcarrier. The entropy lower bound remains exp(-IN-o(N)); the unchanged endpoint upper bound gives the same exponential rate. This covers arbitrary reordering or replacement of the local block, not only adjacent swaps. It does not cover unequal-duration or unequal-depth nonlocal edits.
