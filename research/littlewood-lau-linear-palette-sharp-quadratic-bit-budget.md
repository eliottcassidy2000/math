# The exact leading quadratic bit cost of a full linear Lau palette

Dec 22, 2026. Complement to [Euclid's quadratic-bit global coefficient decoder](https://github.com/eliottcassidy2000/math/commit/5f6c3a0394a07d7e8fc2f5b445cb0063edf502bb) and [Lau, Residue Class Patterns of Consecutive Primes, Theorem 1.5](https://arxiv.org/html/2409.12819v2#Thmtheorem1.5). This is a sharp asymptotic for a deliberately overcomplete dictionary of all bounded zero-sum coefficient vectors, not a lower bound for decoding only the attainable Gilbreath cells.

Let D be the set of integer vectors c on M named labels with sum c_i=0, support<=m and l1 norm<=C; suppose M>=2m-1. A linear residue palette F(c)=sum b_j c_j modulo q is required to separate any two distinct vectors in D by circular distance at least L.

**Sharp leading scale** when C=2^N, m=N+1, M polynomial in N and at least 2m-1:
```
log2 q_min = 2N² + O(N log N + log(L+1))
```
for the least possible prime q with such a palette (more precisely the log L term is additive to both lower and upper). The lower bound applies to every modulus, prime or composite. Euclid's construction supplies the upper and the actual-prime application; the new part is the matching leading coefficient 2 lower bound rather than 1.

## 1. Two disjoint shores and one shared anchor

Choose two disjoint sets X,Y each of m-1 labels, and a further shared anchor a. Put K=floor(C/2). Let S be the nonnegative integer simplex
```
S={x in Z_(>=0)^(m-1): sum x<=K},   |S|=binom(K+m-1,m-1).
```
For each x in S, put the x coordinates on shore X and balance the sum with the negative coordinate at a; call this u(x). Similarly v(y) on Y. Both lie in D. Crucially, all **differences** within each shore simplex still lie in D:
```
||u(x)-u(x')||_1 = 2 max(sum positive coordinate differences,
                            sum negative coordinate magnitudes)
                  <= 2K <= C.
```
The equality includes the anchor coordinate; the last bound holds since each simplex vector totals at most K. This stronger property allows us to use two shores, not just pack the single admissible dictionary.

For all |S|² pairs form the sum of residues F(u(x))+F(v(y)). Suppose two such sums have circular distance <L. By linearity this is exactly the distance between F(u(x)-u(x')) and F(v(y')-v(y)). Both arguments lie in D. They cannot be the same vector unless x=x' and y=y', since their nonanchor supports are disjoint. Separation of D therefore implies separation of the **entire** product simplex, even though sums from different shores need not lie in D. Consequently
```
q >= L * binom(floor(C/2)+m-1,m-1)^2.
```
No distribution assumption or geometric inequality is needed; this is a discrete product packing forced by linearity. With C=2^N,m=N+1 the lower logarithm is 2N²-2 log2(N!)-2N+log2 L+o(1), matching leading coefficient 2. It is the shared anchor that allows disjoint signed difference support while keeping each side separately zero-sum.

## 2. Matching upper with explicit finite constants

Any dictionary element can be represented on an m-subset (allow zeros), with m-1 chosen signed coefficients and the last balanced. Ignoring the final norm check overcounts but gives
```
D_count <= binom(M,m)*2^(m-1)*binom(C+m-1,m-1) = U.
```
Indeed count the m-1 nonnegative absolute magnitudes with total<=C by stars and bars and assign signs. For distinct dictionary elements c,d choose a nonzero coordinate of their difference. Uniformly independent palette values in F_q excluding one forbidden value as in Euclid's prime sieve, with q>2C, make the probability of circular distance<L at most (2L-1)/(q-1). There are at most binom(U,2) unordered comparisons. Thus choose an odd prime with
```
q-1 > (2L-1)*binom(U,2),  q>2C,2L.
```
Such a prime can be selected within a factor two of a threshold once finite excluded prime factors are incorporated. In the asymptotic regime the log gap between upper and lower is at most 2 log2 binom(M,m)+O(m), since the two stars-and-bars counts differ in effective radius by factor two and signs add only O(m) bits. No uncontrolled N² factor remains.

Lau's primary theorem at r=2 has M=8m(m+2) and allows an increasing selected injection from the palette to a consecutive-prime block. Prescribe the affine residues 1+2s_0 b_j modulo q and a common reduced residue modulo 2s_0, with s_0 odd squarefree and q coprime to it. The theorem supplies infinitely many such actual prime blocks. Their signed normalized cell values inherit the exact full decoder; the palette was fixed before the unknown sublist is chosen. This conclusion uses the same actual-prime mechanism as Euclid and is not a stronger consecutive-prime theorem.

## 3. Linearity versus abstract information

If an unconstrained nonlinear encoder were allowed, the required number of messages would simply be |D|, and a cyclic spacing-L assignment needs only L|D| residues. A one-shore simplex gives at least binom(K+m-1,m-1) elements; the dictionary upper above yields at most U. Thus the nonlinear leading bit scale at M=poly(N), C=2^N, m=N+1 is N², while the true physical *linear* map requires 2N². The factor-two penalty is a finite information-theoretic obstruction forced by two independent shores; it cannot be removed by optimizing random palette weights or using a cleverer prime modulus.

This does NOT contradict Parmenides's N² upper for linear decoding of the much smaller formal Gilbreath-cell dictionary, nor Euclid's N²/2 upper for separating cells only within a selected triangle. The two-shore difference argument relies specifically on including every bounded sparse zero-sum coefficient vector, not merely vectors realized by a physical absolute-difference sign board. A sharp rate for that restricted dictionary remains open.

## Three unrelated historical inputs

- [October sunflower owned-support/common horizon](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/sunflower_owned_support_20261020i/README.md): retain disjoint ownership independently of common support. The shared anchor in the present proof is genuinely a single common coordinate; each shore keeps its own data.
- [Exact minimum palettes on the dyadic circulant ladder](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/cauchy_erdos151_dyadic_circulant_minimum_palettes_cube_20261212.md): the embedded cube supplies a sharp physical Hamming separation, rather than relying on an unconstrained counting measure. Here the independent product of simplices is a larger exact linear obstruction.
- [June tournament matrices as universal translation layer](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/tournament-matrix-classic-results-atlas-codex-s210.md): the scalar matrix read and its named graph/register are different information objects. In the palette model additivity of that scalar read forces an extra factor of two in its leading bit length.

This is an exact global decoder cost on finite local prime triangles, not a proof of the distinguished leading wall in Gilbreath's conjecture.
