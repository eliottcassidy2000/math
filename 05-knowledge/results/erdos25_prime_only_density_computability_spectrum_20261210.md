# Erdős #25: even prime-only translated sieves can have noncomputable density

2026-12-10. The [compatible-gcd criterion](https://github.com/eliottcassidy2000/math/blob/e826117563eb9f62c90e25c4bbecd6144f091c6b/05-knowledge/results/slack_seminar_erdos25_compatible_gcd_width_sparse_residue_20261210.md) gives natural density in broad overlap-bounded families. Existence does not imply an effective rate, even with **decidable, pairwise coprime prime moduli**, one common residue label, and no excess over Haar. In this restricted family the possible densities are exactly the right-computably-enumerable reals in \([0,1]\). Moreover a convergence modulus has exactly the information needed to compute the density. For context, [Downey–Jockusch–Schupp](https://arxiv.org/abs/1307.0040) study much broader computable-density spectra; the restriction here is to delayed exclusions supported on primes. This is not a counterexample to [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

## The product is the density, including in the delayed problem

For a decidable set \(S\) of primes, exclude \(n\equiv1\pmod p\) only when \(n\ge p\), for every \(p\in S\). Let \(d\) be the density of the surviving set. Then
\[
 d=\prod_{p\in S}(1-1/p).
\]
A finite subfamily has this limiting product by CRT; its delays remove only finitely many exclusions. If the infinite product is zero, the finite upper bounds force density zero. If the product is positive, \(\sum_{p\in S}1/p<\infty\). One delayed progression of modulus \(p\) contributes at most \(\lfloor X/p\rfloor\) excluded integers up to \(X\), so the reciprocal tail bounds the omitted density uniformly in \(X\). Applying the finite products proves the positive case. The same proof works for any computably assigned residue per prime. Finite products can be listed effectively in decreasing order, so \(d\) is right-c.e., meaning the limit of a computable decreasing rational sequence.

## Every right-c.e. real occurs, with decidable prime membership

Let \(d\in[0,1]\) be right-c.e., with a computable decreasing rational approximation \(d_j\in[0,1]\). Use thresholds \(t_j=\max(d_j,2^{-j})>0\), still decreasing to \(d\). Keep a rational product \(P\), initially 1, and decide membership in \(S\) by scanning the primes in strictly increasing order.

At stage \(j\), omit all still unprocessed primes at most \(2^j\). Then admit consecutive unprocessed primes while admission keeps the product at least \(t_j\). At the first prime whose admission would cross \(t_j\), omit that prime and end the stage. The stage terminates because the product over all remaining primes is zero. The product \(P_j\) at its end satisfies
\[
 t_j\le P_j<t_j+2^{-j},
\]
since the rejected decrement is \(P_j/p<2^{-j}\). Each stage resolves at least one new prime, with no returns to earlier decisions. Thus membership of any input prime is decided after finitely many computable stages, not merely enumerated when positive. Taking the product limit gives precisely \(d\), including 0 and 1.

For example for any c.e. set \(A\subseteq\{1,2,\ldots\}\), the right-c.e. real \(3/4-\sum_{j\in A}4^{-j}/2\) lies in \([7/12,3/4]\) and has the Turing degree of \(A\). Its base-four contribution at position \(j\) outweighs the entire later tail by a fixed margin, so the approximation oracle for the real determines each membership bit successively. Conversely \(A\) computes the real by truncation. The construction thus produces noncomputable positive densities even with a fixed a priori lower bound on density, and realizes every c.e. degree.

## Exact oracle requirement for a convergence modulus

For this decidable prime-only family, any modulus of convergence of the empirical surviving fractions computes \(d\): use the modulus to choose one sufficiently large \(X\) and compute membership up to \(X\) by testing the finitely many primes at most \(X\). Conversely an oracle for \(d\) computes a convergence modulus. To see this, take the prefix \(p\in S,\ p\le Y\), with rational product \(P_Y\), joint period \(Q_Y\), and \(s_Y\) prime moduli. Its empirical discrepancy is at most \((Q_Y+s_Y)/X\): one incomplete period plus at most one rescued integer per initial delay. If \(d>0\), the missing reciprocal mass is bounded by
\[
 \sum_{p\in S,\,p>Y}1/p\le \log(P_Y/d)\le P_Y/d-1.
\]
Thus the oracle can choose a prefix with \(P_Y/d-1\) small and then take \(X\) explicitly large relative to \(Q_Y+s_Y\). If \(d=0\), a finite prefix with \(P_Y\) small suffices for the upper bound. The oracle construction can dovetail the two searches, so it does not need to decide in advance whether \(d=0\). Hence the density and the least oracle strength needed for a convergence modulus coincide. The obstruction is already present in completely independent arithmetic cylinders; it is not due to complicated shared gcds.
