# Andrica central rough-factor annulus: a uniform three-log saving

2026-12-23. **Unconditional local counting bound**, not Andrica's conjecture.
This improves the unstructured central-carrier count by exploiting actual prime
labels, rather than merely the additive hypergraph. Motivated by Hadamard's
mod-3 pair-board capacity and Gauss's translated-lattice observer.

## Theorem

Fix constants C,K>0. Let T tend to infinity and P=T^3. The number of ordered
prime triples (x,y,z), all in [T-C sqrt(T),T+C sqrt(T)], with
P<xyz<=P+K T^(3/2), is O_{C,K}(sqrt(T)/(log T)^3), uniformly in real T.
In Andrica notation this is O(P^(1/6)/(log P)^3).
Multiplicity or repeated factors do not invalidate the upper bound.

### 1. The two-dimensional shell, with only O(1) sum levels

Write x=T+a, y=T+b, z=T+c. Expansion gives
xyz=T^3+T^2(a+b+c)+T(ab+ac+bc)+abc.
Thus |a+b+c|<=3C^2+O_{C,K}(T^(-1/2)). The integer S=x+y+z
therefore takes O_C(1) values, even without the thinner sum-lock premise.

For each level put u=3x-S, v=3y-S, w=3z-S=-u-v. Exactly
27xyz=S^3-S(u^2+uv+v^2)+uvw.
Hence N=u^2+uv+v^2 is in an interval of length O_{C,K}(sqrt T);
also |u|,|v|,|w|=O_C(sqrt T), N=O_C(T). The interval follows by
allowing the entire cubic remainder uvw, which is O_C(T^(3/2)).
In the (x,y) plane this is a translated fixed-shape elliptic annulus
A_S, with squared-radius width O(sqrt T), radius O(sqrt T),
and area O(sqrt T). It is permissible to enlarge to the whole
annulus, even outside the factor collar. Empty or negative inner radii
are clipped at zero.

### 2. Uniform congruence discrepancy

In any residue class of (x,y) modulo d, the number of integer points
in A_S is area(A_S)/d^2 + O((sqrt(T)/d)^(2/3)+1).
For completeness: after rescaling by d, a disk or fixed-shape ellipse
of radius R has uniform translated count area+O(R^(2/3)+1).
For R>=1, bracket its indicator by smooth mollifications of the
ellipses with radii R±delta (fixed shape), delta=R^(-1/3);
the zero Fourier mode costs O(R delta). The Fourier transform
of the disk, by Bessel asymptotics, is O(R^(1/2)|k|^(-3/2))
for k nonzero; a fixed linear change of variables preserves the bound.
The mollifier supplies rapid decay beyond |k|~delta^(-1).
Poisson summation costs O(R^(1/2)delta^(-1/2)) in nonzero modes,
uniformly in the translation. Both are O(R^(2/3)).
For R<1 a constant error suffices. Subtract the two ellipses;
open versus closed inner boundary can be bracketed with the same error.

### 3. A three-line sieve, uniform in S

For a prime ell>=5, exclude x*y*(S-x-y)=0 modulo ell.
The three affine lines have exactly nu_ell=3ell-3 forbidden points
when S is nonzero modulo ell, and 3ell-2 when S=0 (concurrent).
For squarefree d supported on ell>=5, CRT gives nu(d)=product nu_ell.
Set g(d)=nu(d)/d^2. Writing X=area(A_S), the congruence count is
Xg(d)+r_d with

|r_d| << 3^omega(d) (T^(1/3) d^(1/3)+d).

Use Selberg's quadratic upper sieve with weights on d<=Z=T^(1/100)
and primes 5<=ell<=Z. The weights have |lambda_d|<=1 and main term
X/G, where G=sum_{d<=Z} mu(d)^2 product_{ell|d} g(ell)/(1-g(ell)),
over the permitted primes. This is the standard quadratic
minimization; see [Selberg construction](https://kskedlaya.org/ant/chap-selberg.html).
One direct lower bound on G is uniform in S: restrict to primes
ell<=Z^eta with eta a sufficiently small fixed positive constant.
In the unrestricted Euler product of h(ell)=g(ell)/(1-g(ell)),
weight each squarefree d proportionally to h(d). Its expected log d
is sum g(ell) log ell << eta log Z, by the elementary Chebyshev bound.
Markov therefore leaves at least half the weight at d<=Z.
The unrestricted product is product(1-g(ell))^(-1) >> (log Z)^3,
using g(ell)=3/ell+O(ell^-2), uniformly, and Mertens. Hence G>>log^3 T.
For the absolute weight bound, the optimal formula is
lambda_d=mu(d) product_{ell|d}(1-g(ell))^-1 *
(sum_{k<=Z/d,(k,d)=1} h(k))/G.
The denominator contains each coprime k times every divisor of d,
giving |lambda_d|<=1.

For a genuine prime triple in the collar, none of the three factors
is <=Z for large T, so the quadratic sieve majorizes its indicator.
The total absolute remainder over d1,d2<=Z and d=lcm(d1,d2)
is O(T^(1/3) Z^(8/3+o(1))+ Z^(4+o(1))), since d<=Z^2 and
3^omega(d)=d^o(1). Both are o(sqrt(T)/log^3 T).
The main term has the same claimed upper order. Sum over O_C(1) S.

### 4. Exact arithmetic checks and interpretation

Exhaustive integer replay of the transformed product identity on
1<=x,y,z<=30: 27,000 checks. Exhaustive finite-field line union
at ell=5,7,11,13,17,19,23,29,31, every S residue: 155 checks.

The three-prime divisor board here is literally an A2 annulus sieve,
not an analogy based on the number 3. It saves three logarithms from
the elementary geometric O(P^(1/6)) shell count.
The thinner mod-3 one-live rail still gives additional combinatorial
restrictions inside each shell. In particular this estimate is
compatible with Hadamard's arbitrary-carrier v^2/10 bound:
take the minimum of the two available bounds for a subset with v labels.
It does not control unbalanced rough factors, nor prove every H-window
has a prime. A prime-free Andrica window would require its covering
structure elsewhere, not a dense supply of near-balanced triple guards.

Archive roots:
- [THM-4285, two Eisenstein-norm shell/contact](../01-canon/theorems/THM-4285-universal-two-eisenstein-norm-shell-and-exact-contact-trichotomy.md):
  here only one A2 norm and an annulus are needed.
- [S253 covering-min slow/fast hexagonal norm](../07-reflections/the-covering-min-is-a-slow-fast-balance-in-the-hexagonal-lattice-opus-S253.md):
  its cyclotomic lattice becomes our exact centered triple coordinate.
- [Platonic Mittenpunkt, translated centroids](../05-knowledge/results/pollock_gauss_circle_gap_spectrum_20261129/PLATONIC-MITTENPUNKT.md):
  translates and chamber marks now matter because every sieve coset
  has a different center; the error bound is translation-uniform.
