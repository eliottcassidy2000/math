# One gcd in three charts: the eighth wedge, a frieze diamond, and MC3 cycle products

The [signed eighth wedge](https://github.com/eliottcassidy2000/math/blob/57d67e95a184de2238725c2a5723f09770bb82b6/05-knowledge/results/paired_tilings_multiplication_wedge_20261209/README.md) keeps 1≤a≤b≤(N−1)/2 from an odd modulus N. Its **zero mask**, rather than its negative-residue bit, admits an exact dictionary to a determinant-one completion and to MC3's cycle semiring. The [addition/multiplication notebook](https://github.com/eliottcassidy2000/math/blob/57d67e95a184de2238725c2a5723f09770bb82b6/05-knowledge/hypotheses/HYP-9337-multiplication-addition-duality-dictionary.md) motivates keeping the additive return and the multiplicative fiber distinct.

## The visible diamond and the hidden fiber

On any commutative ring put F(a,b)=1+ab, using the marked successor in both addresses. Two exact identities hold:
```
F(a,b)·F(a+1,b+1)−F(a+1,b)·F(a,b+1)=1,
F(a+1,b+1)−F(a,b)−1=a+b.
```
Every contiguous 2×2 block has determinant one; all 3×3 minors vanish because the matrix is the sum of two rank-one matrices. This is a local tame SL₂ frieze relation, not a claim that the whole cyclic board is a positive finite Conway–Coxeter frieze. Without the +1 the multiplicative array has determinant zero. Neither determinant status distinguishes prime from composite modulus.

The information is instead **nonunique completion**, with the nonzero coefficient a kept marked. Over Z/N, the determinant-one diamond with three prescribed entries
```
[a  1]
[−1 z]
```
allows exactly g=gcd(a,N) choices of z: its condition is az=0. The nonzero fillers are precisely the multiplicative annihilator of the a-row; folding z↦−z gives (g−1)/2 nonzero sites on the positive half-row. The extra reflection and transpose reduce this to the usual full wedge, without identifying 0 with the sign bit. More generally az−bc=1 has zero fillers if g∤bc+1, and g fillers otherwise. Two distinct fillers with a≠0 certify a nontrivial factor: gcd(N,z₁−z₂) is neither 1 nor N. Conversely every proper divisor g appears as a completion multiplicity at a=g. At a given a, g is cheap to check by Euclid; finding an a in a prescribed range is a different operation.

## The MC3 cycle chart

In [Bridoux–Crespelle–Phan–Richard's functional-digraph semiring](https://arxiv.org/abs/2504.11943), the product of the a-cycle and N-cycle is a union of gcd(a,N) cycles of length lcm(a,N). There is a literal marked coordinate map: write the product shift as (x,y)↦(x+1,y+1), then take its first return to x=0. The return is y↦y+a mod N, so it has g cycles of length N/g, one per product cycle. The balanced multiplicative wedge row, the matrix-completion fiber and the additive first-return cycle count therefore read the **same** g. This is a comparison on a very special, succinctly specified family, not a reduction claiming to solve division of general sums of functional digraphs. Writing out N vertices or about N²/8 wedge cells is exponential in the bit length of N.

## A global count that does carry a factorization

Let Z(N) count zero sites with 1≤a≤b≤(N−1)/2. The ordered count after folding signs gives
```
Z(N) = (1/8) Σ_(a=1)^(N−1) [gcd(a,N)−1]
       + (1/4)[Π_(p^e || N) p^floor(e/2) − 1].
```
For the first term, count full nonzero ordered pairs with ab=0, divide by four for independent sign changes, and then fold transpose. The correction is half the positive diagonal count; a²=0 has Π p^floor(e/2) solutions before removing zero and folding signs. For a product N=pq of two distinct odd primes, the diagonal term vanishes and Z(N)=(p−1)(q−1)/4. A succinct exact Z(N) oracle on this promise would therefore factor N in polynomial time: p+q=N+1−4Z(N), so take the two quadratic roots. For example N=35 has Z=6. Direct integer replay checked 127 odd moduli through 255, including 46 distinct-prime semiprimes and 690,880 adjacent diamonds. No fast exact Z(N) algorithm is supplied.

## The quantifier boundary

Define the decision problem on binary inputs: does the nonzero wedge have a zero at some a≤B? For odd N≥3 this is the bounded-factor problem, because any proper divisor d has a complementary divisor and the smaller lies in the wedge. A single sorted prime factorization is a **unique canonical certificate** for either answer: multiply the listed prime powers, verify primality in polynomial time by [AKS](https://annals.math.princeton.edu/2004/160-2/p12), and compare the smallest prime with B. The decision problem is therefore in UP∩coUP, in particular NP∩coNP. The search problem is not itself a language in those classes; repeated threshold queries recover the full factorization in polynomially many queries by binary search and division.

An oracle in NP∩coNP is low for NP, and indeed for every positive level of the ordinary [polynomial-time hierarchy](https://research.ibm.com/publications/the-polynomial-time-hierarchy). To see the first step, an NP machine guesses each answer in its adaptive oracle transcript along with a certificate for that answer. Both yes and no answers have such certificates, so the replay is sound. The higher steps follow by induction from the oracle definition Σ_(k+1)=NP^(Σ_k). Even a full-factorization oracle can be simulated this way with the uniquely certified output. No equality P^FACTOR=P is asserted. If this decision problem were NP-hard even under deterministic polynomial-time Turing reductions, the same certified-transcript argument would put NP in coNP. A local multiplication rule, a determinant-one chart, and a complete verifier are not a polynomial-time method to **find** the marked data.

The analogous source-reading caution appears in the [normalized Euclidean SL₂ frame in Project 11](https://github.com/eliottcassidy2000/math/commit/82bfdbf8): a clean determinant-one frame is not by itself a cross-prime selection rule. This note supplies neither a polynomial hierarchy separation nor a common absolute shtuka lattice.
