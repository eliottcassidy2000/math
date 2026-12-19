# Complete affine count for the dyadic triangular example

Combine the [two-scale positive-product chart](https://github.com/eliottcassidy2000/math/blob/54f838f2e3233270afdb8bd12659e2bf2553a5b1/research/markoff-hurwitz-actual-dyadic-square-product-chart.md) and [Euler's other four unit boxes](https://github.com/eliottcassidy2000/math/blob/5cb3cdbef8f8c457fa61a60e0ccd8ba83961b29d/research/markoff-dyadic-all-eight-unit-balls.md) with the affine first-zero boundary of the [Abdón et al. family](https://arxiv.org/html/2612.27711v1). For E=2^m with m≥2 and a odd, put
```
F=−x^E+x^(2E)y^E−x^(2E)y^(2E)z^E+a+E xyz.
```
The nonunit zeros at every modulus are exactly the following two marked groups, with unconditional Haar probabilities of landing in these groups before the final congruence:
```
group                                       mass     output coset
x odd, y≡2 mod4, z odd                       1/16     a−1+2E + 4E Z_2
x odd, y even, all remaining (y,z)           3/16     a−1    + 4E Z_2.
```
Within each group the output is uniform on the displayed additive coset.

## First zero and the free coordinate

Modulo 2, F=x+xy+xyz+1. Thus x must be odd and any nonunit zero has y even; when y is odd, z must be odd too. Fix y even, arbitrary z, and a sign ε=±1 for x modulo 4. In x=ε(1+4t), t∈Z_2, the function (x^E−1)/(4E) is an onto isometry by the principal-unit powering law: the difference of outputs at t,t' has exactly the valuation of t−t'. The variation of the other pure terms, divided by 4E, is strictly contracting because of the factor y^E. The mixed term's variation after division by 4E is ε yz(t−t'), also strictly contracting. Therefore F is uniformly distributed on the coset of its value at x=ε modulo 4E. Since 2^m≥m+2 for m≥2, the terms containing y^E vanish there. The remaining offset is a−1+E ε yz. In the nonunit region ε yz≡2 mod 4 precisely if y≡2 mod 4 and z is odd, and otherwise ε yz≡0. Averaging over y,z,ε gives the two exact laws.

## Complete formula

For k≥1 set
```
L_(j,k)(c)=1_(c≡0 mod 2^min(j,k)) · 2^(-max(0,k−j)).
Q_k(c)=Pr(c+2^(m+3)(1+E)W²+2^(2m+4)UV≡0 mod 2^k)
```
for independent uniform normalized dyadic coordinates W,U,V. Q is explicitly evaluated by the [square–product recursion](https://github.com/eliottcassidy2000/math/blob/77731ccb84d7346ae3254999a385afe31c082d1c/research/markoff-local-square-product-dyadic-gate.md) after the initial powers of two are removed; if a target reaches the activation depth, first force the necessary valuation of W as in the [all-target reduction](https://github.com/eliottcassidy2000/math/blob/20682202a8248f1bff794d717f8fb5da6c1a3d53/research/markoff-hurwitz-wild-activated-critical-values-all-depths.md). The sign of the plane coefficient is a harmless change of one coordinate. Then the full affine count is
```
2^(3k) · [
  (3/16) L_(m+2,k)(a−1)
 +(1/16) L_(m+2,k)(a−1+2E)
 +(1/16) L_(m+4,k)(a−1−E)
 +(1/16) Q_k(a−1+E)
].
```
The last two terms are the four unit boxes of each product sign. This formula also gives k=1 directly by Haar mass. At k≥m+2 all four terms demand **different** classes of a mod 4E: respectively 1, 1−2E, 1+E, 1−E. In other words the two marked bits at the scale E select the only possible carrier of lifts, before any of the deeper mod-eight unit distinctions is needed. At resonance a=1−E the affine boundary already dies at level m+1, while Euler's opposite-sign unit boxes die one level later.

For m=2, direct counts at k=4,5,6,7 give (768,3072,12288,49152) for a=1, (256,1024,4096,16384) for a=−7, (256,2048,8192,65536) for a=−3, and (256,2048,16384,65536) for a=5, reproducing the four carriers. These are exact counts for the one triangular family, not a general dyadic normal form.

Archive transfers: [Gauss's affine valuation seam](https://github.com/eliottcassidy2000/math/blob/e6ca9a861f33046fdb18fbdf11f45330c8b2223d/research/gauss-markoff-affine-valuation-seam.md) distinguishes nonzero from divisible coordinates; [first-hit Collatz carries](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42/research/collatz-first-hit-endpoint-budget-local-law.md) retain the first boundary crossing and a tail bit; [marked Smith comparisons](https://github.com/eliottcassidy2000/absolute-shtuka/blob/01c4202c3b7130c639d4042389980f87ee2d73ea/sources/project04-marked-pencil-exact-two-grade-smith-thickness.md) separate choosing an integral branch from paying its later precision.
