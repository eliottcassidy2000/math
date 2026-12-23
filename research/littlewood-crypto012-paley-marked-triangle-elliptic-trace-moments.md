# 012: Exact Paley marked-triangle elliptic trace moments, with type-conditioned split

Scope: [000012-pq-zcash](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000012-pq-zcash) is specialized cryptography/engineering; manifest only. This is independent finite-field elliptic-curve arithmetic and tournament harmonic analysis based on the user's established interests, not an analysis of that protocol.

For an odd prime power q let chi be the quadratic character extended by chi(0)=0. For lambda not 0,1 put a_lambda=-sum_x chi(x(x-1)(x-lambda)), the Frobenius trace of the Legendre elliptic curve. Extend the same sum to the singular parameters 0,1 for the calculation. Then
sum_{lambda !=0,1} a_lambda = -1-chi(-1),
sum_{lambda !=0,1} a_lambda² = q²-2q-3.
Proof: set g(x)=chi(x(x-1)). For each x the sum over lambda of chi(x-lambda)=0, hence the total first moment over lambda vanishes. Directly a_0=chi(-1),a_1=1. For the squared moment use the exact quadratic-character autocorrelation sum_lambda chi(x-lambda)chi(y-lambda)=q-1 if x=y and -1 otherwise. The off-diagonal identity follows by the ratio bijection lambda -> (x-lambda)/(y-lambda) on lambda!=y, which omits only the field element1. Thus the total square sum is q sum_x g(x)² -(sum_x g(x))². Here sum g²=q-2 and sum g=-1 (the same autocorrelation), and remove two singular squares. This proves the formulas.

For q=3 mod4, orient Paley(q) by u->v iff chi(v-u)=1. Mark (0,1,lambda). If E_+=number of common outneighbors and E_-=number of common inneighbors, then a_lambda=4(E_--E_+). Indeed on unmarked x the indicator difference of all three positive versus all three negative signs is one fourth their sum plus their triple product; summing the single characters over unmarked x cancels because chi(-z)=-chi(z). Thus the exact mean squared marked-neighborhood imbalance is
(q²-2q-3)/(16(q-2)) = [q-3/(q-2)]/16.
This concerns one-vertex extensions of a marked triple, rather than just its isomorphism class.

A marked triple is cyclic iff chi(lambda)=-1 and chi(lambda-1)=+1. Their count is (q+1)/4: expand (1-chi(lambda))(1+chi(lambda-1))/4 over lambda!=0,1 and use autocorrelation. The other three sign pairs each have (q-3)/4 parameters. The map lambda->1-lambda preserves cyclic type and transitive type and sends a_lambda to -a_lambda, by x->1-x and chi(-1)=-1. Therefore every odd trace moment vanishes separately in both types, not just in the total family.

The even moments do NOT split by a simple universal fraction. Exact direct character sums:
q | cyclic count | cyclic square sum | transitive square sum
7 | 2 | 32 | 0
11 | 3 | 0 | 96
19 | 5 | 128 | 192
23 | 6 | 96 | 384
31 | 8 | 128 | 768
43 | 11 | 512 | 1248
47 | 12 | 960 | 1152
59 | 15 | 384 | 2976
67 | 17 | 1280 | 3072
71 | 18 | 1824 | 3072
79 | 20 | 1088 | 4992
83 | 21 | 1920 | 4800

Reproduction: for each prime construct the set of nonzero squares, enumerate lambda=2..q-1, sum signed products over x=0..q-1, accumulate a² by the two Legendre signs above. Each row verifies total q²-2q-3. At 7 all trace-square mass sits on cyclic triples; at 11 the same unmarked tournament class description places it all on transitive triples. This gives a sharp finite illustration of the user's warning that an isomorphism-class triangle alone loses its field-specific elliptic readout. The total and each odd moment are exact; the type-conditioned even fluctuation remains an arithmetic question.

Three roots: [marked Paley cyclic slope loss](https://github.com/eliottcassidy2000/math/blob/345ed48dff4bb19af7fbb283ad417c75bc896694/05-knowledge/results/littlewood_cyclic_crt_palette_paley_slope_loss_20261212.md), [tournament stabilizer subfield conductor](https://github.com/eliottcassidy2000/math/blob/main/research/littlewood-poveda-tournament-stabilizer-all-degree-conductor-a000568.md), [doubly regular arc reversal noise](https://github.com/eliottcassidy2000/math/blob/345ed48dff4bb19af7fbb283ad417c75bc896694/05-knowledge/results/hadamard_seventh_trace_doubly_regular_arc_reversal_noise_20261211.md). This is local Frobenius moment data, not a result about elliptic curve rational rank, BSD, or the named engineering directory.
