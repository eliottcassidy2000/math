# 215: Exact tournament modulo-three score distribution and exponential uniformization

Source [intro.tex](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000215-modulo-orientations-from-networks/tex/intro.tex) reread (earlier mathematical sections read). The general paper constructs orientations with prescribed modular boundaries. Here the complete graph admits an explicit distributional result rather than just existence.

Let d_i=outdeg(i)-indeg(i) mod3 for a uniformly random labeled tournament of size n, and H={d in F3^n:sum d_i=0}. Each edge contributes independent sign times (e_i-e_j). With omega a primitive cube root, for character t in F3^n/<all ones> we have exactly
E omega^(t·d)=(-1/2)^(ab+bc+ca),
where a,b,c are counts of coordinates of t equal to 0,1,2. This gives an explicit finite Fourier inversion for every boundary. No independence of vertex scores is assumed.

## First complete size

At n=4 the zero boundary is impossible: integer divergence is odd, and divisible by three only at +/-3, so every vertex would have to be a source or sink. Exactly the other 26 boundaries occur (finite enumeration). At n=5 all 81 boundaries occur. The exact multiplicities per named boundary by (zero count, +1 count, -1 count) are:
(5,0,0):24; (3,1,1):16; (2,3,0) or (2,0,3):12; (1,2,2):12; (0,4,1) or (0,1,4):8.
Checked by enumerating all 2^10 orientation masks, adding +/-1 to the two endpoints of each edge, and reducing mod3; the valid count-pattern types listed exhaust sum-zero vectors. Multiplicity across label permutations and reversal covers all cases. From n>=5 to n+1, choose the new vertex's incident signs to meet its prescribed divergence (every residue possible for n>=2), subtract their contributions from old prescribed values, and invoke induction. Thus 5 is the sharp first universally attainable size, despite the general packing theorem requiring stronger hypotheses. At n6 the zero boundary has 80 orientations: three outdegree1 vertices form a directed triangle, three outdegree4 vertices form another, all cross edges from the latter to the former; 20 choices of shores times two orientations per triangle.

## Sharp approach to uniform as n grows

Let Z(d)=#zero coordinates. The trivial Fourier coefficient is one. Characters with just one entry different from the other n-1 contribute, after inversion, (-1/2)^(n-1) [3Z(d)-n], because sum of the two nontrivial cube-root characters at d_i is 2 if zero and -1 otherwise. All other coefficients together in absolute value are O(n² 2^(-2(n-2))). Proof: choose a largest residue class of size n-k, then 2<=k<=2n/3, and the cross-cut exponent is at least k(n-k). There are at most 3 C(n,k)2^k t-vectors of this kind, and the factor3 is harmless. For 2<=k<=n/4 the successive upper-bound term ratio is at most 2n 2^(-n/2+1), so the sum is dominated by k=2. For n/4<=k<=2n/3 all cross exponents are at least 3n²/16, and even the entire 3^n character census is negligible. Thus uniformly in d,
3^(n-1) Pr[D=d] = 1+(-1/2)^(n-1)(3Z(d)-n)+O(n² 2^(-2(n-2))).

In particular the all-zero residue vector has the largest absolute leading correction, alternating enhancement/suppression with odd/even n. Relative frequencies are exponentially uniform with the first correction on the scale n*2^-n.

For total variation from the uniform distribution on H we obtain the sharper typical scale:
TV = (1/2)2^(-(n-1)) E_uniform |3Z-n| + O(n² 2^(-2(n-2)))
   ~ sqrt(n/pi) 2^(-(n-1)).
Indeed sample the first n-1 coordinates independently uniformly in F3 and determine the last by their sum. The last zero indicator changes the count by at most one; the binomial count over n-1 entries has variance 2(n-1)/9, so the centered absolute moment divided by sqrt(n) tends to 2/(3sqrt(pi)) by CLT and bounded second moments. This proves the displayed asymptotic. Thus the largest pointwise correction and typical statistical correction differ by sqrt(n).

Three roots: [rooted tournament score defect](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/research/rooted-tournament-score-one-defect-and-regular-deletion-cuts.md), [Paley half-bank slope loss](https://github.com/eliottcassidy2000/math/blob/345ed48dff4bb19af7fbb283ad417c75bc896694/05-knowledge/results/littlewood_cyclic_crt_palette_paley_slope_loss_20261212.md), [Petersen endpoint affine relations](https://github.com/eliottcassidy2000/math/blob/main/research/petersen-endpoint-short-affine-relations-two-three.md). This is a direct tournament counterpart to the peer's mod-three frequency arches, not a result for arbitrary edge-connected graphs or proof of Tutte's conjecture.
