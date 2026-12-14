# A finite-ring read of the Bring trace and one more Euler-product order

[Gauss's quintic wheel identity](https://github.com/eliottcassidy2000/math/blob/cd07650a2fa5cded4b0a2be15a6e549b803f220e/research/gauss_gilbreath_quintic_wheel_bring_elliptic_trace_20261214.md) recovers a signed elliptic trace from the wheel over F_p and F_(p²). One can instead use the wheel over the **prime-square residue ring** Z/p²Z (not the field extension): the only branch disk without a simple sheet reports the missing parity bit. In addition, Hadamard's regularized product has an explicit third-order cancellation by symmetric cube and a mixed Artin–elliptic factor.

## The prime-square ring counts the missing bit

Let F(x)=x⁴(x+1), p>5, c=−4/5, t*=F(c)=256/3125. Write W_p for the number of residues missed mod p and W_(p^e;ring) for the number missed in Z/p^eZ. Since F'=x³(5x+4), any occupied residue except 0 or t* has a simple root. Target 0 has the simple root −1. At t*, the other simple roots number k∈{0,1,3}; as Gauss proves, k>0 iff the Bring quotient trace a_p is even. If k>0, the whole disk lifts by Hensel. If k=0, the only root in F_p is c, and at level p² its disk maps to the single exact lift t* because F'(c)=0. Hence the exact identity

    W_(p²;ring) = p W_p + (p−1)[a_p odd].

Substituting the recovered parity into Gauss's formula gives

    a_p = 30W_p−11p+4+24[p≡1 mod 5]−15
          + 15 (W_(p²;ring)−pW_p)/(p−1).

Thus the signed trace and local quadratic numerator are recoverable without using F_(p²). This is not the same wheel as Gauss's extension-field read; the second count now sees a marked integral defect. With even less data, testing whether the one target t*+p is in the image modulo p² gives the bit; counting its preimages gives exactly k. That distinguishes all three conjugacy types of the action on nonzero E[2], not just the trace parity.

At all levels e, the sole extra missing count in the k=0 case is p^(e−1)−A_e, where

    A_e = 1 + ((p−1)/2) Σ_(1≤s≤floor((e−1)/2)) p^(e−2s−1).

Indeed F(c+h)−F(c)=u h² (1+O(h)) with u=F''(c)/2 a unit and h∈p Z_p. The unit in parentheses has a square root congruent to 1, and h times that square root is an invertible change of local variable; its next digit is changed by exactly the next digit of h. Thus the target image is a unit times the squares of pZ_p. Zero contributes one value and a valuation-2s shell contributes half its unit classes. All base-field absent residues miss every lift, independently of this extra critical disk. The same argument works in an unramified p-adic ring of residue size q with q replacing p for the finite counts and a_q as the trace.

## Complete the elliptic bad-prime ledger in one minimal model

The change X=4x−8, Y=8y+4x+4 takes the Bring quotient to y²+xy+y=x³−x−2, with c₄=25, Δ=−1250 and j=−25/2. [Hadamard independently made the same minimal-model identification in the Abel calculation](https://github.com/eliottcassidy2000/math/blob/4385212b30b9a864cd44cb051e417a72addc934e/research/hadamard_gilbreath_quintic_wheel_rank_zero_abel_exponent_20261214.md). The discriminant is minimal at every prime because no valuation reaches 12. This is [LMFDB 50.a3 (Cremona 50a1)](https://www.lmfdb.org/EllipticCurve/Q/50/a/), the conductor-50 quotient also identified in [Braden–Disney-Hogg](https://arxiv.org/abs/2208.13692). At 2 the node has nonsplit tangent cone (equivalently, in the model y²+(x−1)y=x³−2 its tangent cone at (1,1) is u²+uv+v²), so the local numerator is 1+T. At 5 the additive type IV has numerator 1. By contrast, the quintic over Z/2^eZ and Z/5^eZ has no extra missing lifts beyond base residues: each occupied residue has a simple root, including −1 over the only possible critical target 0. The exact missing counts at these two primes are 2^(e−1), 5^(e−1), respectively (the sole missed residues are 1 at both primes). The two different reduction types should not be inferred from those unmarked fractions.

## Cubic-order regularization of the quintic wheel

Use [Hadamard's factors](https://github.com/eliottcassidy2000/math/blob/ba0bbb466e68c38acaa35b989cfe9d2d276d0321/research/hadamard_gilbreath_quintic_wheel_regularized_elliptic_euler_product_20261214.md) and write R_p for his positive regularized local factor, d for the virtual Artin trace of V, and a for a_p. Retain all terms with size potentially p^(−3/2), with error O(p^(−2)). In 11 log(30W_p/(11p)) the newly retained terms are −ad/(11p²)+a³/(363p³); in log L_p(E,1) the new term is (a³−3pa)/(3p³). The other factors in R_p do not contribute at this order. Combining yields

    log R_p = −ad/(11p²) − 40a³/(121p³) + a/p² + O(p^(−2)).

For arithmetic Frobenius, Sym³ E has trace a³−2pa and E⊗V has trace ad. Hence the explicitly corrected factor

    R_p * L_p(E⊗V,2)^(1/11)
        * L_p(Sym³ E,3)^(40/121)
        * L_p(E,2)^(−41/121)

has log O(p^(−2)), since its three new linear terms are ad/(11p²), (40/121)(a³−2pa)/p³ and −41a/(121p²). Higher terms in these new logs are of smaller order by Hasse and bounded Artin eigenvalues. Each local factor is defined by the indicated actual or virtual Frobenius eigenvalues and is positive at these arguments, with the powers taken over the reals. The absolutely convergent local residual now has logarithmic truncation error O(1/Y) beyond prime Y, by comparison with the integer sum. It gives no convergence assertion for the raw product or an evaluation of the original central-point Euler factors.

**One ring read.** Put W=W_(p²;ring). The quotient floor(W/p) is W_p and the remainder is either 0 or p−1. Thus W alone recovers a_p with the formula above, without any separate field count. In fact only W modulo pM is needed with any integer M satisfying 30M>4√p: the remainder recovers parity, the quotient recovers W_p modulo M, and Hasse makes the congruence class of a_p modulo 30M unique. This decoder is independent of the Eisenstein alias for cubic-extension field traces described in [Euler's obstruction](https://github.com/eliottcassidy2000/abstract-structures/commit/7d769fa4852875a306ed6a6c8e7ebf617d9996b2), and distinct from [Gauss's one-field decoders](https://github.com/eliottcassidy2000/math/blob/e4e195c56859c4527db5cc4fba06c4ea000c2ce1/research/gauss_gilbreath_quintic_one_field_trace_by_torsion_20261214.md).
