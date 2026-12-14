# Odd-prime affine branch rigidity even below the Wieferich exponent

Euler's [same-image argument](https://github.com/eliottcassidy2000/abstract-structures/blob/dd4d0c78b63e7281a56c2301aa364a40006dd462/cards/marked-ray-escape/pascal-seam-two-stage-transition-rigidity.md) fixes the continuous labeled p-adic table when the contraction exponent reaches the valuation of the first doubling return. The same rigidity actually holds for **every positive contraction exponent**, including below that valuation. What survives in the finite proof is a bounded precision loss, not an odd-prime analogue of convergence for actual Collatz orbits.

Fix an odd prime p. On Z_p take H(x)=x/2 and F(x)=p^a u x+c with a≥1 and u,c units. Any continuous self-map C commuting with these two labeled maps is the identity. No bijectivity, affine hypothesis, or odd-function hypothesis is needed. Consequently the maps F with constants c and −c have the unique continuous labeled conjugacy x↦−x.

Let o=ord_p(2), w=v_p(2^o−1), b=max(a,w). Choose t=o p^max(0,a−w). By the odd-prime lifting formula v_p(2^t−1)=b. The maps F and H^t F H^(−t) have the same slope λ=p^a u and their constants differ by d=(1−2^(−t))c, of valuation b. Hence their images are exactly the same coset I=c+p^a Z_p. Since C commutes with both, on I it commutes with translation by d. By continuity, it commutes on I with all translations in p^b Z_p.

Pull this translation back through F. For any h∈p^(b−a) Z_p, its output translation λh lies in p^b Z_p. The equality C(F(x)+λh)=C(F(x))+λh is exactly
```
F(C(x+h)) = F(C(x)+h).
```
Injectivity of F implies that E(x)=C(x)−x is constant on every residue class modulo p^(b−a). This is the step below the threshold a<w: the translation does not fill I, but it makes the unknown error a function of finitely many digits. Commuting with H fixes zero. Also E(F(x))=λE(x). Once k a≥b−a, F^k(x) and F^k(0) have the same error because they agree modulo p^(b−a). That error is λ^k E(0)=0; cancellation in Z_p forces E(x)=0. For the claim about conjugacy, compose any such conjugacy with negation and apply the commuting version.

## Finite precision form

Suppose C is only given modulo p^n with n>b and commutes with the same labeled maps there. On the image coset it still commutes with every translation in p^b Z/p^n, by cycling through multiples of d. Pull-back through F now cancels λ only modulo p^(n−a), so E modulo p^(n−a) is a function of the class modulo p^(b−a). Iterating k=ceil((b−a)/a) times gives
```
C(x) ≡ x mod p^max(0,n−a(1+k))
```
using E(F^k(0))=0 and v_p(λ^k)=ka. If a≥w this loses only a digits; below the threshold the displayed finite bound need not be sharp. For example the base-two Wieferich prime 1093 and a=1 fall in the below-threshold case (2^1092≡1 mod 1093²): one loses at most w digits, even though the initial same-image translation has extra valuation. The result concerns labels in an affine modular diagram, not the branch guards of the usual integer map. See also the [finite odd-table Collatz fibers](https://github.com/eliottcassidy2000/math/blob/bd3918dd56dd229d9dafeb992450dcf125da8569/research/signed_collatz_mixed_odd_tables_fiber_monodromy_20261214.md) for what finite conjugacies can hide.
