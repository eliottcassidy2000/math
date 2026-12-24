# Exact finite-horizon Collatz descent and one-predecessor sieve

Let S(x)=oddpart(3x+1) on positive odd integers. Test the initial site for a smaller odd predecessor, then at every t≤T test both S^t(n)<n and whether S^t(n) has a smaller odd predecessor than n. Every success certifies that n is not the least counterexample. The exact relative natural density of odd starts left by this particular sieve is computable to depth T in O(T²) arithmetic operations. Unlike the [even seam spill bank](https://github.com/eliottcassidy2000/math/commit/a5a76be27f51f7f7dac7ab50c30d16c449e1d15e) this does not have to distinguish which ascent or reserve produced an endpoint.

## The single-state recurrence

Write a_t=v2(3 S^(t−1)(n)+1), V_t=Σ_(j≤t) a_j, and b_t=floor(log₂ 3^t), with V_0=b_0=0. Set e(a)=1 if a odd and 2 if a even. Apart from finitely many integers for each fixed T, surviving the two depth-t tests is equivalent to

    V_t ≤ b_t,       V_t−e(a_t) ≤ b_(t−1).

Indeed a fixed valuation word gives an affine orbit value with slope 3^t/2^V_t. Since S^t(n)≡2^(−a_t) mod 3, its least positive odd predecessor is (2^e(a_t) S^t(n)−1)/3, of slope 3^(t−1)/2^(V_t−e(a_t)). The second comparison has exceptional slope equality only at t=1 and V_1=e(a_1), when this predecessor is n itself. Direct slope equality is impossible for t≥1. Uniform finiteness follows even before restricting to fixed valuation words: along a trajectory with no direct descent yet, every input is ≥n and S^t(n)/n≤(3+1/n)^t/2^V_t. For n sufficiently large depending only on T, (3+1/n)^t<2^(b_t+1) holds at every t≤T, so no surviving word has V_t>b_t. Only finitely many remaining words can contribute exceptional comparisons.

At depth zero, exactly n≡2 mod 3 is excluded by a smaller predecessor (namely (2n−1)/3). Each exact valuation prefix with total V_T=s is one odd input class modulo 2^(s+1), hence has relative mass 2^−s among odd starts. To see the prefix induction, translation by 2^(s+1) changes its endpoint by 2·3^t, which ranges over odd classes at the next 2-adic depth; specifying the next exact valuation a chooses one residue among 2^a refinements. The initial modulo-three gate remains independent by CRT.

Initialize C_0(0)=1. For 1≤u≤b_t sum C_(t−1)(s) over s<u with u−e(u−s)≤b_(t−1); these are the counts of surviving words ending at u. Because b_t−b_(t−1) is 1 or 2, the predecessor gate does nothing unless u=b_t=b_(t−1)+2. At that top cell retain only even final valuations; equivalently sum over s of the same parity as u. Plain and parity-split prefix sums implement the routine in O(T²) arithmetic operations, with O(T) live counters. Its exact relative density among odd starts is

    (2/3) Σ_s C_T(s) 2^−s.

## Controls and limits

The first deleted valuation word beyond direct tests is (1,1,1,3) at depth four. For example 79→119→179→269→101 has not dropped below 79, but 67→101 certifies a smaller common future. At depths 4,5,6,8,10 the residual masses are 1/8, 3/32, 19/256, 27/512, 29/768. At depth 20 it is about .01071421 (direct tests with the same initial gate: .01283595); at 40 about .00160308 versus .00199075. Replayed all odd residues in the complete dyadic periods through depth ten. The recurrence computes the exact density of this local test, not the density of divergent starts. The fact that the local residual tends to zero follows already from the direct-test envelope: the valuation sum in the cylinder law has mean 2T, above the linear slope boundary b_T. This does not establish pointwise convergence, nor cover every possible joining certificate.

The [Plasma sparse-input block law](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/joint_digits.tex#L910-L955) also tracks a clock and an offset but concerns a sampled late-time state. Here the offset is used only to bound finite exceptional seeds; the surviving limiting residue mass at each fixed horizon needs just the exact valuation counter.
