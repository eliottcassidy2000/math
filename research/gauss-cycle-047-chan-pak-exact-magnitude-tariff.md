# The exact magnitude gate for modular Chan–Pak compilers

Cycle 62/223, 000047 (source protocol excluded; manifest title only). Link [full mixed CRT reachability](https://github.com/eliottcassidy2000/math/commit/efcba5bbb8bf0480a235c130bcb76609c273beda) and [complete finite moving-root spectrum](https://github.com/eliottcassidy2000/math/commit/9728c1317991c6f929b88c8b58e727d042ec936b) to the integer question.

For any set A of positive odd Hamiltonian counts that realizes all odd classes modulo all powers of two, define its height tariff
R_A(N)=max_(r odd,1≤r<N) min{h∈A: h≡r mod N}, N=2^k.
Every minimum exists by local saturation. This is a sharp numerical target rather than another residue test.

## Finite complement iff almost-linear height
If A has finite complement in the positive odd integers, with largest missing L (take L=−1 if none), then for N>L, R_A(N)=max(N−1,N+L)=N+L. Conversely, if R_A(N)≤N+o(N) along ALL large powers of two, A contains every sufficiently large odd integer. For a missing odd q, choose the least power N>q so N≤2q. Its least representative is ≥q+N, whereas the assumed inequality would require q≤o(N), impossible for large q. Thus eventual exact coverage is equivalent to R_A(N)=N+o(N). A positive-density result follows even from uniform R_A(N)=O(N): the N/2 distinct residue representatives are all below C N, giving a positive lower bound for the density of A (use consecutive dyadic scales to interpolate). This is the magnitude condition that must accompany congruence transport.

For the actual moving-root grammar, previous exact census gives R_A(2^k)=2^k+2647 for k=12,13,14,15: the initial 29 misses lie below 2^k and their first lifted representatives are present within 65,535; the largest is the lift of 2647. This is a FINITE exact height observation, not a theorem beyond these scales. The new goal is a controlled estimate of the excess R_A(N)−N; proving it sublinear in N uniformly in k would settle eventual scalar reachability in the grammar.

The explicit complete-chart compiler has length O(k²) on pure dyadic targets. Each of P,K,M multiplies u by at most2, and h≤u, hence R_A(2^k)≤2^{O(k²)} unconditionally. The logarithmic witness theorem gives the converse scale in terms of actual attained h. This creates a quantified gap from the proven finite near-linear behaviour to the all-scale bound.

## Exponential-magnitude obstruction for the thinner spine
For the palette single-active-module spine the previous proof bounded the number of distinct values through X by exp(O(log X · log log log X/log log X)), yet it realizes every odd dyadic residue. Therefore if its maximal least representative is R_spine(N), counting N/2 distinct required values implies
log R_spine(N)=Ω(log N · log log N/log log log N).
Indeed substitute Y=log R into log N≤O(Y log log Y/log Y); if Y≤c log N·log log N/log log log N for sufficiently small c the inequality fails (and if Y is larger the desired lower bound already holds). In particular R_spine(N) exceeds N^C eventually for EVERY constant C. Full congruence coverage can hide a superpolynomial minimal magnitude overhead. This gives a rigorous scale distinction between a locally dense thin grammar and the much richer moving-root grammar.

## Fixed-root numerical height clue (independent exploration)
At g=1 on K, put w=x/2 and H=1+2b(w). The E_r binary parsing yields b(0)=0, b(2v)=b(v)+v, b(2^(r+1)v+2^r−1)=b(v)+2^r v+2^(r−1) for r≥1. Induction gives w/2≤b(w)≤w, so scalar height is comparable to the binary register. For every k=1,…,18 an increasing w scan found all b residues mod 2^k, with maximal least w/N respectively 0.5,2.25,3.25,2.3125,5.375,6.21875,8.40625,8.47266,10.67578,11.04297,13.39258,14.54492,17.93982,19.51929,20.23779,21.17946,19.285995,26.781387. At k=18 the last first-hit was w=7,020,580. This suggests a coupon-collector-scale fixed-root residue compiler: if uniform O(N log N) were proved, this would provide a polynomial height compiler, not eventual integer coverage. The stronger moving-root near-linear height target remains decisive. No extrapolation of actual integer reachability from this finite scan.

## Archive joins
- [Unit-offset-ray audited lines](https://github.com/eliottcassidy2000/math/commit/e035e29e1e48316d403cc455b5fc6e4718609806): exact ray offset and finite small-coefficient coverage; the tariff keeps the missing integer magnitude explicit.
- [Frozen word pressure](https://github.com/eliottcassidy2000/math/commit/d857997a8a908812005e45317e45a512ed53c92e): count by actual height, rather than word length.
- [Staircase recursive models](https://github.com/eliottcassidy2000/math/commit/c81ebafa90713acb2c8c7dca53184c89490f6f94): actual rooted staircase versus aggregate tournament count.
- [Earlier branch code](https://github.com/eliottcassidy2000/math/commit/49988a89eedce166a5ce174f0697db7c75423c62) already derived the palette spine sparsity; the present consequence compares its least lifts with the full residue compiler.
Neither an infinite magnitude estimate of the required near-linear form nor a full Chan–Pak proof is claimed.