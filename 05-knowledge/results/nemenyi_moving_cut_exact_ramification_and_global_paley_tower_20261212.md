# Exact ramification for moving cuts and a common Paley tower

[Cauchy’s paired cuts](https://github.com/eliottcassidy2000/math/commit/4d28cfed2b3350099ea3593c6902f6ef3ed892ae) keep the nonreduced Frobenius pullbacks. [Heraclitus’s static test](https://github.com/eliottcassidy2000/math/commit/4a2ea7e1fb294cb41aee01fcd2c81605b415dff7) measures the initial translated degree at the mark. Together they give an exact minimum ramification index at *every* moving depth.

## Exact minimum and an explicit witness

Let P be a multiaffine integer polynomial, let v_p(P(1))=1, and let d be the smallest degree of a monomial with unit coefficient in the translated polynomial P(1+Y). Assume such a monomial exists (then d≥1). Among finite local extensions in which P(X^(p^h)) has a zero with all X_i≡1, the minimum ramification index is exactly d p^h. For an arbitrary integer m>0 the same minimum for P(X^m) is d p^v_p(m).

Proof: in the translated chart X=1+T the reduction of P((1+T)^(p^h)) is P(1+T^(p^h)), with initial degree d p^h. At any integral specialization T in the maximal ideal, all nonconstant terms below that degree are divisible by p before specialization and have valuation >e in the uniformizer normalization. Terms at that degree and above have valuation at least d p^h. If e<d p^h, none cancels the constant term of valuation e.

For equality, choose the support I of one such degree-d unit coefficient, set X_i=1+T for i∈I, and set all other X_i=1. The resulting univariate polynomial on the p^h-cut has degree exactly d p^h by multiaffinity and the unit top coefficient. Its reduction is that top monomial only. Its constant term is P(1), so it is Eisenstein after dividing by its unit leading coefficient. A root gives a totally ramified extension of exactly this degree and gives the desired section. It also gives a number field of minimal possible degree for this *single* local requirement. For m=p^h q with (p,q)=1, taking qth roots is a bijection on principal units by Hensel's lemma. This proves the arbitrary-m version locally, without imposing divisibility-by-dp^h conditions on all extensions above the minimum.

## Simultaneous sections on one coherent Paley(11) tower

Use the two arcs (0,1),(2,5) from Heraclitus’s exact audit. Each lies in 17290 Hamilton paths, and both lie in 3697. Setting their common weight to Y and the other weights to one gives

    H(Y) = 95095 + 34580(Y−1) + 3697(Y−1)²
         = 3697Y² + 27186Y + 64212.

At each p in {5,7,13,19}, the translated quadratic is Eisenstein. Let y be either root of H; choose once and for all compatible roots y_m of y, so y_m^m=y and y_mn^n=y_m. Set the two arc weights to y_m in D_m, and all others to one. These are points carried to one another by the paired power maps.

In fact [Q(y_m):Q]=2m for every m. The prime 5351 divides 64212=12·5351 just once and does not divide 27186 or 3697. H has a simple zero modulo 5351 at Y=0. Its local lift has valuation one, so the quadratic field has a degree-one 5351-adic place with v(y)=1 (choose this embedding for the chosen root). Therefore Z^m−y is Eisenstein at that place, giving the field degree. This also proves H(Z^m) irreducible over Q by its degree.

For every prescribed p∈{5,7,13,19}, H((1+T)^m) mod p has a factor T^(2p^h) and a coprime unit-at-zero factor, where h=v_p(m); this follows from H(1+Y)≡3697Y² and m=p^h q. Hensel factorization over Z_p isolates a monic factor of degree 2p^h whose reduction is T^(2p^h). The other factor has unit constant coefficient, so that isolated factor has constant valuation one and is Eisenstein. Since H(Z^m) is globally irreducible, this factor gives a place of the *same* number field Q(y_m) with exactly the minimum local ramification 2p^h and the all-one residual mark. Thus all four local minima coexist at places of a coherent global tower. We make no claim that 2m is the least degree for simultaneous places on the full multivariable chart.

The equality here is a finite-place section and ramification result. It produces neither an absolute shtuka nor a missing ordinary Hamilton-path count.
