# Random block phases control late exposure in Erdős #25

**PROVED, restricted random-phase model. General Erdős #25 remains OPEN.** This is a natural-density statement for almost every phase realization, not a conclusion for arbitrary deterministic phases. It uses the start convention in [Conjectures.io #25](https://conjectures.io/problems/erdos25-erdos-25): a modulus \(d\) can exclude \(n\) only when \(n\ge d\).

## Block maximal theorem

Partition distinct positive moduli into finite blocks \(D_j\). Fix any residue template \(a_{j,d}\pmod d\) within each block and put \(P_j=\operatorname{lcm}(D_j)\). Let \(V_j\subseteq\mathbb Z/P_j\mathbb Z\) be its union of full congruence classes, of density \(b_j\). Translate all residues in block \(j\) by the same random shift \(s_j\), uniform modulo \(P_j\). **No assumption at all** on the joint law of these shifts. One may also give each progression an arbitrary finite start (even a phase-dependent one), as long as it only omits initial terms of the shifted full progression. Let \(U\) be the resulting union, and \(\beta(s)\) the Haar mass of the union of all the shifted full classes in the profinite integers.

1. If \(\sum_j b_j(1+\log(1/b_j))<\infty\) (zero terms interpreted as zero), then almost surely \(U\) has natural density \(\beta(s)\), and thus logarithmic density \(\beta(s)\).
2. With only \(\sum_j b_j<\infty\), both density averages converge to \(\beta(s)\) in \(L^1\), and the lower natural and lower logarithmic densities equal \(\beta(s)\) almost surely. This does not assert almost sure convergence along the entire sequence.
3. More precisely, the probability that *any* positive initial interval has normalized natural exposure from the omitted blocks \(j>J\) exceeding \(t>0\) is at most \(t^{-1}\sum_{j>J}b_j(1+\log(1/b_j))\). The same bound works for harmonic exposure normalized by \(H_N=\sum_{n\le N}1/n\). A phase law bounded by \(c_j\) times uniform on the individual block is allowed on multiplying the \(j\)-th bounds by \(c_j\).

**Proof.** For a single periodic indicator \(f\) of mean \(b\), set \(M(s)=\sup_{N\ge1}N^{-1}\sum_{n=1}^N f(n-s)\). Then \(\Pr(M>t)\le\min(1,b/t)\). To see this directly, first allow only lengths at most \(L\). On a long integer segment, sweep all starts admitting an interval with average \(>t\), greedily taking the leftmost uncovered such start and one witnessing interval. The chosen intervals are disjoint, cover every such start in the segment, and extend at most \(L\) beyond its right end. Their total length times \(t\) is bounded by the total \(f\)-mass in the extended segment. Divide by the segment length and let it tend to infinity, then let \(L\) increase. Integrating the tail from 0 to 1 gives \(\mathbb E M\le b(1+\log(1/b))\). Summation by parts shows that the normalized harmonic average of every prefix is a convex combination of the ordinary prefix averages, so it too is bounded by \(M\).

For a finite collection of blocks, removing finitely many startup terms does not affect its periodic density \(\beta_J(s)\). These densities increase to \(\beta(s)\) by continuity of Haar measure. At every \(N\), the difference between the union's average and its finite-block average is bounded by \(\sum_{j>J} M_j(s_j)\); the actual delayed tail is a subset of the full-class tail. Tonelli and Markov give assertion 3, and the entropy sum makes the bound tend to zero almost surely as \(J\to\infty\), proving 1. For 2, at each fixed \(N\) the expected residual exposure of either kind is at most \(\sum_{j>J}b_j\), by uniformity individually at each integer. The Haar truncation error is at most that same sum deterministically. Finite-block convergence and bounded convergence then prove the \(L^1\) assertion. Take a deterministic common subsequence where the sum of the two \(L^1\) errors is at most \(2^{-2k}\); Markov and Borel–Cantelli give almost sure convergence there. The full-sequence liminf is at least every \(\beta_J(s)\), hence at least \(\beta(s)\), proving equality.

The single-block **ordinary maximal** cost is sharp in order and constant for a singleton mask: at the phase with first hit at \(r\in[1,P]\), the maximum is \(1/r\) (all later hits are spaced by \(P\)). Thus its expected maximum is \(H_P/P\), asymptotic to \(b\log(1/b)\), \(b=1/P\). This shows why that logarithm arises in this proof, not that the entropy hypothesis itself is necessary for density.

## Example with divergent reciprocal mass and no common phase symmetry

For each increasing integer \(L=L_j\), use a fresh finite alphabet of primes \(p>2L\), all exceeding those in previous alphabets, with \(\lambda=\sum 1/p\in[L,L+1]\) (Euler's divergence, stopping on first reaching \(L\)). Take **all** products of \(2L\) distinct alphabet primes as the moduli of this block, with zero template. Blocks have disjoint prime alphabets and different moduli, and the gcd of a block's moduli is 1. In Haar space the block event is \(S\ge2L\), with \(S\) the sum of independent Bernoulli variables of means \(1/p\). Hence
\[
 b_j\le 2^{-2L}\mathbb E 2^S
 \le\exp(1-(2\log2-1)L).
\]
But the sum of reciprocal moduli is the elementary symmetric sum of order \(2L\) in the numbers \(1/p\). Summing ordered tuples one choice at a time loses at most \((2L-1)/(2L)<1\) of \(\lambda\) at any step. This sum is at least \((L-1)^{2L}/(2L)!\), which tends to infinity by Stirling. Thus \(L_j\) can grow so that total block entropy is arbitrarily small while the reciprocal sum of the moduli diverges.

Take all \(s_j=\lfloor P_j T\rfloor\) for **one** uniform \(T\in[0,1)\). Individual phases are uniform; for two disjoint prime alphabets the periods are coprime. This pair of shifts is supported on at most \(P_i+P_j-1<P_iP_j\) states, so it is not invariant under simultaneous translation by 1 (which acts transitively). Nevertheless the density theorem applies. Neither a per-modulus summable estimate nor directly invoking ergodicity of the joint phase law accounts for this example.

## Exact check and next obstruction

All 1,022 binary periodic masks with period \(1\le P\le9\), and all 8,194 ordered-phase bounds, were checked using integer comparisons:
~~~python
from fractions import Fraction
masks = checks = 0
for P in range(1, 10):
    for w in range(1 << P):
        a = [(w >> s) & 1 for s in range(P)]
        # Longer prefixes average whole-period means with a remainder.
        peaks = sorted((max(Fraction(sum(a[(s+i)%P] for i in range(k)), k)
                            for k in range(1,P+1))
                        for s in range(P)), reverse=True)
        for k, peak in enumerate(peaks, 1):
            assert k * peak <= sum(a)
            checks += 1
        if w == 1:
            assert peaks == [Fraction(1,r) for r in range(1,P+1)]
        masks += 1
assert (masks, checks) == (1022, 8194)
~~~

A next test is to price the **delayed** per-block maximal function instead of the full-period maximal function. The sharp singleton logarithm above is driven by the very term that a legitimate start removes. Can an arbitrary finite block of distinct moduli nevertheless recreate that logarithm after all starts, or is its average delayed maximum \(O(b_j)\) uniformly? This remains open here and is distinct from proving the deterministic original problem.

Idea provenance (not proof dependencies): the [Lucas summand-graph split](https://github.com/eliottcassidy2000/math/commit/e992a76d60dac6308eecc55ff4983922f50751b4) distinguishes multiplicity of representations from support (reciprocal mass versus block mass here); the [ear-cut Walsh refinement](https://github.com/eliottcassidy2000/math/commit/c4e6cfd66013f2b5349b61afe80b9bf7fa9d8ee9) suggests measuring the hidden extremal event before averaging; the [quarter-dyadic Collatz clock](https://github.com/eliottcassidy2000/math/commit/918e97bfafdd7a7a9de903b03fe00ae683d86bec) suggests separating the marginal model from the joint clock rather than importing stationarity.
