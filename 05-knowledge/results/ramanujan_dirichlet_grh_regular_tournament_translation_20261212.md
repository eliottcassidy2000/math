# Dirichlet GRH as a norm bound for marked regular tournament differences

**Exact equivalence, not a proof of GRH.** For each modulus, a finite bank of ordinary regular tournaments takes the Chebyshev ledger of primes and prime powers as coefficients. Its marked difference matrix simultaneously exposes every Dirichlet character, including characters of even order. The conjectural part is a bound on how large that arithmetic combination can grow.

## The ordinary tournament bank

Let G=(Z/qZ)^×, m=|G|. Use a common marked vertex set of size 4m+1: an apex and two banks L,R, each consisting of a two-port pair for each g in G. For every pair, orient apex→minus→plus→apex. For every pair of distinct pairs, take one of the two directed checkerboards across it: the corresponding 2×2 skew-adjacency block in the chosen direction is either J or -J, where J=[[1,-1],[-1,1]]. Fix an order with the left bank before the right bank. Within each bank choose all forward blocks -J, and use that orientation on every cross-bank block for the reference tournament T_empty. In T_a, a in G, change to +J precisely for blocks L_g,R_(ag). Every board is regular: within a pair the internal and apex incidences cancel, contributions from other pairs vanish by their row sums, and the apex splits each pair.

On each pair use normalized vector d=(1,-1)/sqrt(2). Because 2J acts by 4 on d and vanishes on the pair-constant line, in the common marked frame
```
(A(T_a)-A(T_empty))/4
      = [[0,P_a],[-P_a^t,0]] on the two difference banks,
        and zero on all other directions;
(P_a f)(g)=f(ag).
```
The group does not need to act as tournament automorphisms. That distinction matters at moduli with 2-torsion: an automorphism of a finite tournament cannot be an involution (it would reverse an arc between interchanged vertices), but such a residue multiplication is fully retained in P_a. The relative orientation of the ports must be kept when taking the difference of matrices.

## An exact matrix oracle for the prime ledger

For real X>=2 let psi(X;q,a)=sum of von Mangoldt weights Lambda(n) over n<=X with n≡a mod q. Form the skew matrix
```
K_q(X) = sum over a in G of (psi(X;q,a)-X/m) (A(T_a)-A(T_empty))/4.
```
The left-to-right block in difference coordinates is B=sum (psi(X;q,a)-X/m)P_a. On the character function chi, P_a has eigenvalue chi(a). Characters form an orthonormal basis after normalization, so B is normal over C and its singular values are exactly
```
|psi(X,chi) - 1_(chi principal) X|, counted for every character mod q.
```
The nonzero singular spectrum of K_q is two copies of this spectrum with zeros omitted; in particular its operator norm is the largest of these values. Once the aligned sum is formed, taking its norm is basis invariant. For exact inversion before taking the spectrum, the row of B at the identity lists psi(X;q,a)-X/m; the spectrum alone does not recover their assignment or the complex phases. Equivalently a bound ||K_q(X)||<=t is positivity of the Hermitian matrix tI+iK_q(X), since the eigenvalues of iK_q are plus and minus those singular values, along with zeros.

For this fixed modulus, GRH for Dirichlet characters induced from conductors dividing q is **equivalent** to the following statement: for all epsilon>0, ||K_q(X)||=O_(q,epsilon)(X^(1/2+epsilon)). Taking all moduli gives Dirichlet GRH including ordinary RH. More explicitly, the principal block gives the ordinary zeta prime-sum test (omitting the finitely many ramified prime powers costs O_q(log X)); the orthogonal difference channels give the nonprincipal tests. Subtracting the *observed* mean psi(X,chi_0)/m instead of X/m discards the principal test completely.

For the forward direction use the Dirichlet explicit formula, as in [Rubinstein–Sarnak, §2, (2.1)–(2.2)](https://personal.math.ubc.ca/~gerg/teaching/592-Fall2018/papers/1994.Rubinstein.pdf#page=6), with the principal pole supplied separately. On the critical line each zero term has size sqrt(X)/|rho|; the usual zero count gives the log-squared factor at a truncation of order X. Working at half-integer X avoids prime-power endpoint errors; otherwise pass to the nearest half-integer with an O(log X) change. Fixed bad Euler factors from induction have only O_q(log X) total prime-power weight. Conversely on Re(s)>1,
```
-L'(s,chi)/L(s,chi) - 1_(chi principal) s/(s-1)
  = s integral from 1 to infinity of [psi(t,chi)-1_(chi principal)t] t^(-s-1) dt .
```
The proposed bound makes the right hand side holomorphic on Re(s)>1/2 (choose epsilon strictly less than the distance from the boundary on each compact set). A zero in that region would give a nonzero logarithmic-derivative residue. The functional equation and its nontrivial-zero symmetry then give the claimed GRH. This proof uses no prime-race equidistribution or extra independence of zero ordinates.

## What this translates, and what it does not

- The [Riemann-hypotheses problem dossier](https://github.com/eliottcassidy2000/each-problem/tree/main/riemann-hypotheses) decomposes as principal RH plus the nonprincipal prime-residue channels, both in one finite tournament frame.
- The [absolute-shtuka matrix-seam dossier](https://github.com/eliottcassidy2000/each-problem/tree/main/absolute-shtuka) uses common marked frames to compare or contract binary boards. This gives a literal shared operation: the same paired-port difference implements an arithmetic translation bank and turns products P_a P_b into P_(ab). It is not a construction of a shtuka, or a reduction of either conjecture to the other.
- The [archived fixed-height tournament covariance criterion](https://github.com/eliottcassidy2000/math/blob/6fb6a619b4d6b4016ba19434f20adef862998f47/05-knowledge/results/grh_cyclic_tournament_covariance_20261204/README.md) realizes positive moment prefixes via one cyclic tournament under GRH. The present bank instead uses a fixed number of regular boards per modulus and keeps the actual prime coefficients visibly external. Neither makes the arithmetic inequality true merely by construction.
- A natural next theorem would control the norm using the genuine prime provenance of the coefficient sequence. All templates being regular does not help by itself: putting all arithmetic mass in the identity residue gives B proportional to the identity (up to mean subtraction) and can make nonprincipal channels grow linearly.

[Exact integer replay](https://github.com/eliottcassidy2000/math/blob/d339ad169f87149f3d6057f08a875de2660eb8bd/05-knowledge/results/replays/dirichlet_grh_regular_tournament_transfer.mjs) on moduli 2 through 46 checked all 649 template boards and 370,417 marked block entries. It checks tournament regularity and the factor of four in the compression, not the conjectural estimate.

## A smaller carrier: apex triangles give 2m+1 vertices

Allow a separate reference for each residue. Take the carousel on 2m+1 vertices ordered apex, L_1,…,L_m,R_1,…,R_m, with each vertex beating the next m. For any residue multiplication a, relabel the right bank so that its indexed matched pairs are L_g,R_(ag). For every g the match lies in a directed cycle apex→L_g→R_(ag)→apex. Reverse all m of these triangles to obtain a second tournament. They are edge-disjoint (they only share the apex), so both tournaments remain ordinary and regular. The half-difference D_a has exactly its L,R block equal to P_a; the L,apex column is constant −1 and the R,apex column constant +1. All other blocks are fixed by skew symmetry or zero.

Form D=sum c_a D_a using the same arithmetic coefficients c_a=psi(X;q,a)−X/m, and put sigma=sum c_a. On the two mean-zero shore spaces the matrix is exactly the skew dilation of B restricted to nonprincipal characters. On the orthogonal three-space formed by the two normalized constant shore vectors and the apex, D is sigma times
```
[[0,1,-sqrt(m)],[-1,0,sqrt(m)],[sqrt(m),-sqrt(m),0]].
```
Thus the principal channel has singular value sqrt(2m+1)|sigma| twice, with one zero. Scale this known channel back, or use the unscaled operator norm: either gives the very same GRH equivalence at fixed q, because the factor is fixed. For the observed-mean-centered variant sigma=0, there is no extra factor. The identity row still inverts all marked prime errors.

The 2m+1 board size is minimal **for this full-dimensional spectral target**: take a generic real coefficient vector (e.g. only c_identity nonzero) so both copies of the m character magnitudes are nonzero. A difference of two regular tournament skew adjacencies, or a linear combination of such differences, has the constant vector in its kernel, and to expose 2m nonzero singular values needs at least 2m+1 vertices. The smaller realization exchanges a single common reference and unit normalization for residue-dependent reference boards and one known principal scale; it does not give a lower bound against all other encodings of GRH.
