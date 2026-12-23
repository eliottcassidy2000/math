# Cyclic 60/223 — 000025: exact smallest leading coefficient for arbitrary-degree all-prime Newton rails
Source: [pinned constant-noise opening](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000025-kem-from-constant-noise-lpn/README.md); only the high-level distinction between sparse and dense structure. Independent prime-wheel mathematics, no noisy-equation recovery. Extends [the full sparse binary cutoff](https://github.com/eliottcassidy2000/math/commit/a0f2af396bc2de2701ceb3c810b6f4dbb76558a3).

## Exact theorem
For any d>=2 let c_j be nonnegative integers with c1=1, c_d>0. Set integer offsets S(n)=2 Σ_{j=1}^d c_j C(n,j), n>=0. Among all such degree-d Newton words admissible modulo EVERY prime, the minimum possible leading coefficient is exactly
    M_d = product of odd primes p such that some p^e lies in (d/2,d].
Equivalently the highest base-p digit of d is 1. Empty product is 1. This is a complete min-leading-coefficient classification of synthetic wheel-admissible words, not actual prime occurrences.

Necessity is the preceding high-slab sieve: for each such P=p^e, if c_d≠0 mod p some high coefficient in [P,d] is nonzero, and sampling r=k−P at the first nonzero one, n=PN+r, fills the wheel. Thus M_d divides c_d.

## Sufficiency, local construction then CRT
Fix c_d=M_d. For every odd p<=d require local values P(n)=S(n)/2 omit 2, or any specified residue where convenient, with P(0)=0,P(1)=1,P(-1)=0 mod p.
If p divides M_d, simply take the quadratic word c1=c2=1, all other residue coefficients zero: it omits a residue and has the three prescribed values.
Otherwise write d=aL+b, L=p^e the highest p-power<=d, 2<=a<=p−1, 0<=b<L. Write n=LH+r, 0<=r<L and 0<=H<p. By Lucas, Newton basis elements are products C(H,j) C(r,k). All lower-degree H coefficients j<a may be ARBITRARY functions of r, because the indices jL+k<d. For the very highest H coefficient prescribe c_d C(r,b) in the binomial basis, meaning ordinary leading coefficient g(r)=c_d C(r,b)/a! mod p.
For each r build a polynomial F_r(H) of degree <=a with top coefficient g(r), omitting 2. Impose F_0(0)=0,F_1(0)=1,F_(L−1)(p−1)=0 (three distinct r since L>=p>=3). If g(r)=0, any allowed constant works. Otherwise choose a monic degree-a polynomial with NO ROOT in F_p and specified nonzero constant term (target-2)/g(r), shift its variable so the specified H is zero, multiply by g(r) and add 2. Other r may use target0 at H0=0. This always exists: in F_(p^a) choose an element of prescribed norm corresponding to the constant term. Each norm fiber has (p^a−1)/(p−1)>p^(a−1) elements; the union of all proper subfields has at most Σ_{j=1}^{floor(a/2)}p^j<p^(a−1) for a>=3, p>=3, and at most p for a=2. Thus a full-degree element yields an irreducible monic polynomial with that constant term.
Expand F_r in binomial H coordinates; then each lower coefficient function in binomial r coordinates (triangular Newton inversion). Its top coefficient is exactly the prescribed c_d C(r,b), giving degree d and leading c_d mod p. The three pinned values give c0=0,c1=1 and alternating sum Σ(-1)^j c_j=0 mod p. For -1 use all base-p digits p−1, i.e. period pL−1 by Lucas.
Now combine each coefficient by CRT over odd p<=d. Keep c1=1 and c_d=M_d exactly; choose nonnegative residues for c2,...,c_(d−1). Their alternating sum is a multiple of the product of all odd p<=d. For d>=4 increase c2 or c3 by a nonnegative multiple of that product to make the alternating sum EXACTLY zero. This preserves all small prime wheels and the leading coefficient. For d3 the explicit word (1,4,3) works; d2 (1,1). For every p>d the rational binomial denominators are invertible, so P(0)=P(-1)=0 gives a collision on F_p, hence an omitted residue. Mod2 the doubled offsets are zero. This proves existence and sharpness.

## Explicit constructions and replay
- d=3, M=3, word (1,4,3)
- d=4, M=3, word (1,1,3,3)
- d=5, M=15, word (1,16,0,0,15)
- d=6, M=5, word (1,11,25,10,0,5)
- d=7, M=35, word (1,71,0,35,70,0,35)
- d=8, M=35, word (1,71,105,0,0,0,0,35)
- d=9, M=105, word (1,106,0,0,0,0,0,0,105)
- d=10, M=21, word (1,43,63,42,21,42,21,21,63,21)
At degrees 6 and10 the minima drop from 15 to5 and105 to21, respectively: the leading-coefficient staircase is genuinely nonmonotone. Constructed all minima for d3..45 by explicit rootless degree-two/three factors with prescribed constants (decompose a into twos and threes), inverse Newton interpolation and CRT. Checked 319 small-prime wheels and 102,207 residue values, plus exact alternating collision. At d43,44,45 the minimum is 20,231,720,805. Earlier exhaustive tiny local coefficient tests agree with the theorem.

## Three archived roots
- [Congruence-supported product gap checkpoints](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/congruence-supported-product-gap-checkpoints.md): leading coefficient must carry the simultaneous prime-power slab product.
- [Gilbreath unscaled switch-bank small-prime guards](https://github.com/eliottcassidy2000/math/blob/fbfeefabea8108d1e6920883921ddaad5c36c15a/research/weil-gilbreath-unscaled-switch-bank-small-prime-guards.md): CRT construction handles small wheels exactly but does not certify prime adjacency.
- [Binomial obstruction and unit-coset moment lift](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binomial-obstruction-and-unit-coset-moment-lift.md): normalized digit coefficients and their lifts furnish the missing sufficiency.
This is the strength and LIMIT of the prior sparse cutoff: high-degree all-prime mathematical rails DO exist, at a sharp price in leading coefficient. It does not prove the Gilbreath prime-origin condition.
