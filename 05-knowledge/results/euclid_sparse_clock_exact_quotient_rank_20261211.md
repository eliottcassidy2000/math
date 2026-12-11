# Sparse locks can force any p-power minimum quotient rank

2026-12-11. Extends [Euler's coherent sparse lock](https://app.slack.com/archives/C0CR5PHT4LR/p1797004130854639) and the [full squarefree norm-limit obstruction](https://github.com/eliottcassidy2000/math/commit/8d1f72bd77c3b4a3ea9a0f86d6c76dee9294eedd). The characterization is for the unit transport, not a noninvertible Frobenius.

Fix an odd prime p. Let G be the product of the unit decks at all odd primes, let g be the diagonal element −2, and put M=Z_p[[G]]/([g]+2). For a closed subgroup H containing g define the evaluation height h by
```
{phi(g) : phi in Hom_cont(H, Z_p additive)} = p^h Z_p,
```
taking h=infinity if this ideal is zero. This is indeed an ideal; if nonzero its least valuation occurs and a character attaining it can be normalized to phi(g)=p^h. Write −2=omega*u with omega its Teichmüller unit and u in 1+p Z_p, and put delta=v_p(log(u))−1>=0.

**Exact rank spectrum.** If h is infinite, M has no continuous H-equivariant quotient of positive finite Z_p-rank. Otherwise the possible positive ranks of continuous finite-free H-equivariant quotients are exactly the positive multiples of
```
p^max(0,h−delta).
```
In particular, at p=3 (delta=0), suitable infinite sparse locks force the smallest ranks to be 1,3,9,27,... . This concerns continuous quotients of compact lattices; on tensoring with Q_p the displayed rank is the vector-space dimension.

## Rank lower bound

On any such rank-n quotient, g acts by the scalar −2. The determinant gives a continuous character H -> Z_p^×; take its principal unit and apply log/p to get a continuous additive character. Its value at g is n log(u)/p. This is nonzero and has valuation v_p(n)+delta, proving necessity and the divisibility of n.

## Construct a quotient that attains the bound

Take an additive character phi with phi(g)=p^h and minimal h. Its image is all Z_p: otherwise divide by the common power of p to decrease h. If h<=delta use beta=exp(log(u)/p^h) in Q_p. If h>delta let u_0=exp(log(u)/p^delta), choose beta with beta^(p^(h−delta))=u_0, and put K=Q_p(beta). In either case beta^(p^h)=u and [K:Q_p]<=p^max(0,h−delta). The unit beta has residue one (in the second case its p-power reduction is one in characteristic p), so beta^a is defined continuously for a in Z_p, by extending integral powers. In detail, for a principal unit in a finite extension its powers p^j tend to one, for instance by passing to a finite-index principal-unit subgroup on which log/exp are inverse.

At the prime-p deck, lift the coordinate of H to its Teichmüller unit omega_p. Then the character chi(b)=omega_p(b)*beta^phi(b) is continuous on H, and chi(g)=−2. To extend to a read on G, construct continuous functions F_n:G -> O_K/p^n by choosing successively smaller open normal U_n of G with chi trivial mod p^n on H intersect U_n. In G/U_n choose one representative for each H-orbit and a lift of the earlier value there; extend over the orbit by chi mod p^n. Choose 1 as representative on the identity orbit and its value 1. The stabilizer condition ensures the choices are compatible and the limit F has F(bg)=chi(b)F(g) for b in H (here g in this equation stands for any argument of F). Integrating F against the completed group ring gives an H-equivariant map into O_K; it annihilates ([g]+2) since chi(g)=−2. Integration is just the compatible sequence of finite coefficient sums mod p^n.

Its image contains 1 and all chi(H). For b with phi(b)=1, powers of chi(b) span K over Q_p, since omega_p(b) belongs to Q_p^× and beta generates K. Hence the compact image is a finite free Z_p-lattice of rank [K:Q_p]. The lower bound now implies equality with the proposed minimum. If h is finite then H is not open: every open subgroup of G has dense finite-support torsion, so it has no nonzero continuous additive characters. Thus G/H has arbitrarily many disjoint nonempty clopen subsets. Translate and restrict F to each of these subsets (viewed upstairs as H-invariant clopen subsets of G) to produce jointly full-span reads into K^m, attaining every multiple.

## Realize each height on an arbitrarily sparse bank

For each j>=1 choose a different prime r_j with v_p(r_j−1)=j+h and v_p(ord_(r_j)(−2))=j. Such primes are infinite for each j,h. Here is the exact [Frobenius-class argument](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1996d/cheb.pdf): over Q(ζ_(p^(j+h+1))) adjoin a root z of z^(p^(h+1))=−2. This binomial is Eisenstein at any prime over 2 because 2 is unramified in that cyclotomic base. Take the cyclotomic automorphism with exponent 1+p^(j+h), lift it fixing z (by the binomial basis), and compose with z -> ζ_(p^(h+1))^(p^h) z. This element fixes all p^(h+1)-st roots of unity, fixes z^p, but acts freely on the p^(h+1) roots of −2. Any prime in its Frobenius class has the stated valuation of r_j−1, and −2 is a p^h-th power but not a p^(h+1)-st power in its residue field. The latter means that the p-part of its order is exactly p^j. Primes in each class can be chosen beyond any prescribed spacing.

Inside the cyclic p-Sylow at r_j, choose a generator gamma_j with gamma_j^(p^h) equal to the p-primary part of g there. Impose coherent exponents in the bases gamma_j modulo p^(j+h), leaving the complementary prime-to-p factors at each marked prime and all other prime decks unrestricted. This is a closed subgroup H isomorphic to Z_p times a product of finite groups with dense torsion. The locked exponent of g is exactly p^h, and continuous additive characters vanish on the other factor. Its evaluation height is h, not merely at most h.

As checks of the prime condition at p=3, the first four j=1,2,3,4 can use primes (307,109,811,3889) at h=1 or (3943,17659,25759,71443) at h=2. Each was checked by modular powering for the two adjacent power-residue thresholds. No estimate of the sizes of the later primes is needed or asserted.
